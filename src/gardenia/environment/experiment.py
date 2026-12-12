"""Environment runner and audit exports, separate from physics and lifecycle."""
from dataclasses import asdict
import json
import sys
from matplotlib.figure import Figure
from matplotlib.backends.backend_agg import FigureCanvasAgg
from gardenia.experiment import prepare_output,write_json
from gardenia.mre_experiment import write_csv,table_data
from gardenia.environment.core import Environment,run_schedule


def run_environment(config,out):
    directory,info=prepare_output(config,out)
    env=Environment(config.definition,config.episode)
    info.update(model=env.description,time_scale=asdict(config.episode.time_scale),
                units={'t_s':'seconds','s_norm':'dimensionless','w_m':'metres','dt_s':'seconds'},
                command=sys.argv,source_data_sha256=table_data(full=True)[1])
    write_json(directory/'metadata.json',info)
    run_schedule(env,config.schedule)
    steps=[]
    for step,(_,segment,_) in zip(env.steps,env.segments):
        row=asdict(step)
        row.pop('observation')
        for field in ('command','applied'):
            row[field]=json.dumps(row[field],sort_keys=True,allow_nan=False)
        row['solver_settings']=json.dumps(asdict(segment.settings),sort_keys=True)
        steps.append(row)
    write_csv(directory/'steps.csv',steps)
    write_csv(directory/'trajectory.csv',env.trajectory)
    write_csv(directory/'observations.csv',[asdict(o) for o in env.observations])
    diagnostics=[]
    if config.definition.diagnostics is not None:
        for point in env.trajectory:
            step=env.steps[point['step_id']-1]
            row={**point,'diagnostic_error':None}
            try:
                values=config.definition.diagnostics(env.model,point['s_norm'],point['w_m'],step.applied)
                json.dumps(values,allow_nan=False)
                row.update(values)
            except Exception as error:
                row['diagnostic_error']=f'{type(error).__name__}: {error}'
            diagnostics.append(row)
        keys=dict.fromkeys(k for r in diagnostics for k in r)
        write_csv(directory/'physics.csv',[{k:r.get(k) for k in keys} for r in diagnostics])
    final=env.steps[-1]
    metrics={'status':env.status,'terminated':final.terminated,'truncated':final.truncated,
             'event_time_s':final.event_time_s,'final_known_state':asdict(env.state),
             'steps':len(env.steps),'nfev':sum(s.nfev for s in env.steps),
             'diagnostic_failures':sum(r['diagnostic_error'] is not None for r in diagnostics)}
    write_json(directory/'metrics.json',metrics)
    info.update(run_status='solver_failed' if env.status=='solver_failed' or metrics['diagnostic_failures'] else 'complete',
                solver_settings=[asdict(r.settings) for _,r,_ in env.segments])
    write_json(directory/'metadata.json',info)
    fig=Figure(figsize=(8,5),layout='constrained');FigureCanvasAgg(fig);ax=fig.subplots()
    ax.plot([r['t_s'] for r in env.trajectory],[r['w_m'] for r in env.trajectory])
    for t,_ in config.schedule:
        if t<=env.state.t_s:
            ax.axvline(t,color='grey',linestyle='--',alpha=.4)
    ax.axhline(config.episode.w_stop_m,color='grey',linestyle=':')
    ax.set(xlabel=f'Время (с), шкала: {config.episode.time_scale.kind}',ylabel='W (м)',title=f'2А: {env.description["id"]} · {env.status}')
    fig.savefig(directory/'trajectory.png',dpi=140)
    (directory/'report.md').write_text(f'''# Этап 2А — запуск среды

| Показатель | Значение |
|---|---|
| Модель | {env.description['id']} |
| Статус | {env.status} |
| Время события, с | {final.event_time_s} |
| Шаги | {len(env.steps)} |
| Шкала | {config.episode.time_scale.kind}: {config.episode.time_scale.source} |
| SHA / dirty | {info['git_commit']} / {info['git_dirty']} |

Это проверка архитектуры. Физические допущения v1.2 и калиброванная шкала не означают
валидацию реальной плазмы. Результаты тестов и допуски — в отдельном пакете acceptance_2a.
''',encoding='utf-8')
    return env.status!='solver_failed' and metrics['diagnostic_failures']==0
