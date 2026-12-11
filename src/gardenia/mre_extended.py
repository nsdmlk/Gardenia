"""Stage 1C (Russian 1В): fixed calibration, delayed ECCD and all 60 pairs.

Production code uses the working MRE only. Supplied reference results are
independent test evidence, never inputs to model integration or fitting.
"""
from dataclasses import asdict, replace
import math

import numpy as np
from matplotlib.figure import Figure
from matplotlib.backends.backend_agg import FigureCanvasAgg

from gardenia.experiment import prepare_output, write_json
from gardenia.mre_experiment import provenance, table_data, write_csv
from gardenia.physics.mre import MREParameters, MagneticIsland, ThresholdContinuation, quadrature_time
from gardenia.solvers import solve
from gardenia.switching import solve_switched
from gardenia.validation import positive_real


TAU_SOURCE = 'calibrated_table2_A_w0_0.1247_offset0_delay0'
UNITS = {'s': 'dimensionless t/tau_r', 'w_m': 'm', 'offset_m': 'm',
         'delay_seconds': 's', 'tau_r_seconds': 's (calibrated)',
         't_event_seconds': 's (calibrated, from start)',
         't_post_seconds': 's (calibrated, after ECCD on)',
         'error_post_pct': '% (signed)', 'error_event_pct': '% (signed)',
         'D_class_per_m': '1/m', 'D_bs_per_m': '1/m', 'D_cd_per_m': '1/m',
         'j0_A_per_m2': 'A/m^2', 'd_m': 'm', 'I_cd_A': 'A',
         'dw_ds': 'm per dimensionless s', 'eta_cd': 'dimensionless', 'overlap': 'dimensionless'}


def calibration(config):
    if config.physics != MREParameters() or config.solver.w_stop_m != .001:
        raise ValueError('Stage 1C calibration requires the approved default physics and W_stop=0.001 m')
    settings = replace(config.solver, w0_m=.1247)
    qtime = quadrature_time(MagneticIsland(config.physics, 'A'), settings)
    rows, _ = table_data(full=True)
    published = next(r['tA_pub_seconds'] for r in rows
                     if (r['w0_m'], r['offset_m'], r['delay_seconds']) == (.1247, 0, 0))
    tau = published/qtime
    return {'tau_source': TAU_SOURCE, 'tau_r_seconds': tau,
            'scenario': 'A', 'w0_m': .1247, 'offset_m': 0., 'delay_seconds': 0.,
            'w_stop_m': .001, 'quadrature_stop_s': qtime, 'published_seconds': published,
            'implied_eta_ohm_m': .82 * (4*math.pi*1e-7) * config.physics.rs**2/tau,
            'independent_time_scale': False}


def time_metrics(result, tau=None, source='none'):
    if tau is None:
        if source != 'none':
            raise ValueError('A time source requires a time scale')
        event = post = None
    else:
        tau = positive_real('tau_r_seconds', tau)
        if not isinstance(source, str) or not source.strip() or source == 'none':
            raise ValueError('Seconds require an explicit time source')
        event = None if result.trajectory.stop_s is None else tau*result.trajectory.stop_s
        post = event-tau*result.s_on if event is not None and result.status == 'event_reached' else None
    return {'tau_r_seconds': tau, 'tau_source': source,
            't_event_seconds': event, 't_post_seconds': post}


def evaluate_case(config, record, scale):
    settings = replace(config.solver, w0_m=record['w0_m'])
    s_on = record['delay_seconds']/scale['tau_r_seconds']
    results, metrics, models = {}, {}, {}
    for name in ('A', 'B'):
        on = MagneticIsland(config.physics, name, offset_m=record['offset_m'])
        off = replace(on, on=False)
        off_adapter = ThresholdContinuation(off, settings.w_stop_m)
        on_adapter = ThresholdContinuation(on, settings.w_stop_m)
        result = solve_switched(off_adapter, on_adapter, settings, s_on)
        trajectory = result.trajectory
        seconds = time_metrics(result, scale['tau_r_seconds'], scale['tau_source'])
        published = record[f't{name}_pub_seconds']
        metrics[name] = {
            'status': result.status, 'stop_s': trajectory.stop_s,
            'w_at_on_m': result.w_at_on_m, 's_on': s_on,
            'nfev': trajectory.nfev, 'message': trajectory.message,
            'continuation_calls': off_adapter.calls_below_threshold+on_adapter.calls_below_threshold,
            'settings': asdict(replace(settings, rtol=trajectory.settings.rtol)),
            'segments': [{'phase': 'active' if s_on == 0 or i == 1 else 'free',
                          'settings': asdict(segment.settings), 'status': segment.status,
                          'stop_local_s': segment.stop_s, 'nfev': segment.nfev,
                          'message': segment.message}
                         for i, segment in enumerate(result.segments)],
            **seconds,
            'error_post_pct': None if seconds['t_post_seconds'] is None else 100*(seconds['t_post_seconds']/published-1),
            'error_event_pct': None if seconds['t_event_seconds'] is None else 100*(seconds['t_event_seconds']/published-1),
            'calibration_point': name == 'A' and (record['w0_m'], record['offset_m'], record['delay_seconds']) == (.1247,0,0),
        }
        results[name], models[name] = result, (off, on)
    a, b = (metrics[n]['t_post_seconds'] for n in ('A','B'))
    ratio = a/b if a is not None and b is not None and a > 0 and b > 0 else None
    ratio_pub = record['tA_pub_seconds']/record['tB_pub_seconds']
    return results, models, {'scenarios': metrics, 'ratio_model': ratio, 'ratio_pub': ratio_pub,
                            'ratio_error_pct': None if ratio is None else 100*(ratio/ratio_pub-1),
                            'ratio_unavailable_reason': None if ratio is not None else 'Both positive post-on event times required'}


def pair_row(record, metrics):
    row = dict(record)
    for name, result in metrics['scenarios'].items():
        row.update({f'{name}_{k}': v for k,v in result.items() if k not in ('settings','segments')})
    row.update({k:v for k,v in metrics.items() if k != 'scenarios'})
    return row


def aggregate_groups(rows):
    groups = []
    for offset in (0.,.01,.02):
        for delay in (0.,2.):
            cases = [r for r in rows if r['offset_m'] == offset and r['delay_seconds'] == delay]
            group = {'offset_m': offset, 'delay_seconds': delay, 'expected': 20,
                     'attempted': 2*len(cases),
                     'completed': sum(r[f'{n}_status'] == 'event_reached' for r in cases for n in ('A','B'))}
            for metric in ('post','event'):
                for exclude in (False, True):
                    values = [r[f'{n}_error_{metric}_pct'] for r in cases for n in ('A','B')
                              if r[f'{n}_error_{metric}_pct'] is not None
                              and not (exclude and r[f'{n}_calibration_point'])]
                    suffix = '_excluding_calibration' if exclude else ''
                    group[f'n_{metric}{suffix}'] = len(values)
                    group[f'rms_{metric}_pct{suffix}'] = math.sqrt(sum(v*v for v in values)/len(values)) if values else None
            groups.append(group)
    return groups


def save_case(config, record, scale, directory):
    directory.mkdir(parents=True, exist_ok=False)
    results, models, metrics = evaluate_case(config, record, scale)
    write_json(directory/'metrics.json', {'case': record, 'physics': asdict(config.physics),
                                         'units': UNITS, **metrics})
    for name, result in results.items():
        off, on = models[name]
        rows = []
        for s, w in zip(result.trajectory.s, result.trajectory.w_m):
            # The seam is stored once, with the right-hand (active) diagnostic.
            active = bool(s >= result.s_on and result.status != 'event_before_on')
            rows.append({'s':float(s), 't_seconds_calibrated':float(s)*scale['tau_r_seconds'],
                         'w_m':float(w), 'eccd_on':active,
                         **(on if active else off).diagnostics(float(w))})
        write_csv(directory/f'trajectory_{name}.csv', rows)
    return results, metrics


def convergence_cases(base):
    yield 'base', base
    for step in (1e-3,1e-4,1e-5):
        yield f'max_step_{step:g}', replace(base, max_step_norm=step)
    yield 'joint_fine', replace(base, rtol=1e-10, atol_m=1e-12, max_step_norm=1e-5)


def relative_change(base, fine):
    return abs(base/fine-1) if base is not None and fine is not None and fine > 0 else None


def convergence(config, scale, records):
    rows, checks, details = [], [], []
    for record in records:
        if record['w0_m'] != .1247:
            continue
        by_variant = {}
        for variant, settings in convergence_cases(replace(config.solver, w0_m=.1247)):
            _, _, metrics = evaluate_case(replace(config, solver=settings), record, scale)
            by_variant[variant] = metrics['scenarios']
            details.append({'variant':variant, 'case':record, **metrics})
            for name, m in metrics['scenarios'].items():
                rows.append({'variant':variant, 'scenario':name, **record, **m['settings'],
                             **{k:v for k,v in m.items() if k not in ('settings','segments')}})
        for name in ('A','B'):
            base, fine = by_variant['base'][name], by_variant['joint_fine'][name]
            event_change = relative_change(base['stop_s'], fine['stop_s'])
            width_change = relative_change(base['w_at_on_m'], fine['w_at_on_m'])
            checks.append({'scenario':name, **record, 'event_relative_change':event_change,
                           'w_at_on_relative_change':width_change,
                           'passed':base['status'] == fine['status'] == 'event_reached'
                           and event_change is not None and event_change <= 1e-4
                           and width_change is not None and width_change <= 1e-4})
    return rows, checks, details


def plots(directory, controls, groups, config, scale):
    figure = Figure(figsize=(12,10), layout='constrained'); FigureCanvasAgg(figure)
    axes = figure.subplots(3,2)
    for i, offset in enumerate((0.,.01,.02)):
        for j, delay in enumerate((0.,2.)):
            axis = axes[i,j]
            for name, result in controls[(offset,delay)].items():
                r = result.trajectory
                line, = axis.plot(r.s*scale['tau_r_seconds'], r.w_m*1000, label=f'{name}: {result.status}')
                if r.stop_s is not None:
                    axis.plot(r.stop_s*scale['tau_r_seconds'],r.w_m[-1]*1000,'o',color=line.get_color())
            axis.axvline(delay, color='grey', linestyle='--', label='ECCD on')
            axis.axhline(config.solver.w_stop_m*1000, color='grey', linestyle=':', label='Порог')
            axis.set(title=f'Смещение {offset*100:g} см; задержка {delay:g} с',
                     xlabel='Калиброванное время от начала (с)', ylabel='W (мм)')
            axis.grid(alpha=.2); axis.legend(fontsize=7)
    s = config.solver
    figure.suptitle(f'Этап 1В · рабочая MRE · W₀=124,7 мм · τ_cal={scale["tau_r_seconds"]:.3f} с\n'
                    f'rtol={s.rtol:g}; atol={s.atol_m:g} м; max_step={s.max_step_norm:g} (норм.)')
    figure.savefig(directory/'control_trajectories.png', dpi=150)
    figure = Figure(figsize=(11,5),layout='constrained'); FigureCanvasAgg(figure)
    axis = figure.subplots(); x = np.arange(len(groups))
    for shift, metric, label in ((-.18,'post','После включения — основная'),(.18,'event','От начала — диагностика')):
        axis.bar(x+shift,[g[f'rms_{metric}_pct'] if g[f'rms_{metric}_pct'] is not None else np.nan for g in groups],
                 width=.36,label=label)
    axis.set_xticks(x,[f'{g["offset_m"]*100:g} см / {g["delay_seconds"]:g} с\nN={g["n_post"]}/{g["expected"]}' for g in groups])
    axis.set(ylabel='RMS относительной ошибки времени (%)', xlabel='Смещение / задержка',
             title='Сравнение с таблицей 2 · калиброванная шкала времени\nКалибровочная точка включена; отдельный расчёт без неё — groups.csv')
    axis.legend(); axis.grid(axis='y',alpha=.2)
    figure.savefig(directory/'group_errors.png',dpi=150)


def study(config, out):
    scale = calibration(config)  # Compute exactly once, including convergence runs.
    records, digest = table_data(full=True)
    if 2/scale['tau_r_seconds'] >= config.solver.s_end:
        raise ValueError('Stage 1C horizon must be later than the 2-second switch')
    directory, info = prepare_output(config, out)
    info.update(provenance(config))
    info.update(stage='1C (1В)', **{k:scale[k] for k in ('tau_source','tau_r_seconds')},
                calibration=scale, units=UNITS, data_sha256=digest,
                time_units='dimensionless s and calibrated seconds',
                primary_time_metric='t_post_seconds', seam_diagnostics='right-hand active RHS; seam stored once')
    write_json(directory/'metadata.json',info)
    write_json(directory/'calibration.json',scale)
    rows, controls = [], {}
    for record in records:
        label = f'w_{record["w0_m"]:.4f}_offset_{record["offset_m"]:.2f}_delay_{record["delay_seconds"]:g}'
        results, metrics = save_case(config,record,scale,directory/'pairs'/label)
        rows.append(pair_row(record,metrics))
        if record['w0_m'] == .1247:
            controls[(record['offset_m'],record['delay_seconds'])] = results
    groups = aggregate_groups(rows)
    conv, checks, details = convergence(config,scale,records)
    write_csv(directory/'table2_comparison.csv',rows)
    write_csv(directory/'groups.csv',groups)
    write_csv(directory/'convergence.csv',conv)
    write_json(directory/'convergence_checks.json',{'checks':checks})
    write_json(directory/'convergence_details.json',{'attempts':details})
    free_model = MagneticIsland(config.physics,'A',on=False)
    adapter = ThresholdContinuation(free_model,config.solver.w_stop_m)
    free = solve(adapter,replace(config.solver,w0_m=.1247,s_end=.02))
    write_csv(directory/'free_trajectory.csv',[{'s':float(s),'w_m':float(w)} for s,w in zip(free.s,free.w_m)])
    write_csv(directory/'free_rhs.csv',[{'w_m':float(w),'dw_ds':free_model(0,float(w))}
                                      for w in np.linspace(config.solver.w_stop_m,.2047,501)])
    plots(directory,controls,groups,config,scale)
    completed = sum(g['completed'] for g in groups)
    convergence_ok = all(c['passed'] for c in checks) and all(r['status']=='event_reached' for r in conv)
    numerical_ok = completed == 120 and convergence_ok and free.status != 'solver_failed'
    summary = {'pairs':len(rows),'individual_attempts':2*len(rows),'completed':completed,
               'primary_pairs':sum(r['offset_m']==r['delay_seconds']==0 for r in rows),
               'calibration':scale,'groups':groups,'convergence_attempts':len(conv),
               'convergence_acceptance':convergence_ok, 'numerical_acceptance':numerical_ok,
               'reference_comparison_test':'tests/test_mre_extended.py compares 120 normalized times at the committed base configuration; tolerance 1e-5; see pytest log',
               'free_branch':{'status':free.status,'stop_s':free.stop_s,'nfev':free.nfev,
                              'message':free.message,'settings':asdict(free.settings),
                              'continuation_calls':adapter.calls_below_threshold},
               'limitations':['Calibrated seconds, not an independent prediction',
                              'Primary t_post disagreement for delays is retained',
                              'Working Gaussian offset model, not full spatial overlap',
                              'Small-width extrapolation and fixed-equilibrium limitations remain',
                              'Physical acceptance belongs to the physicist; no RL or real-plasma validation']}
    write_json(directory/'summary.json',summary)
    info.update(run_status='complete' if numerical_ok else 'incomplete',numerical_acceptance=numerical_ok,
                pairs=len(rows),individual_attempts=2*len(rows),completed=completed)
    write_json(directory/'metadata.json',info)
    table = '\n'.join(f'| {g["offset_m"]*100:g} | {g["delay_seconds"]:g} | {g["rms_post_pct"]} | {g["rms_event_pct"]} | {g["completed"]}/{g["expected"]} |' for g in groups)
    (directory/'report.md').write_text(f'''# Gardenia — этап 1В: расширенная серия

| Поле | Результат |
|---|---|
| Коммит / изменённое дерево | `{info['git_commit']}` / `{info['git_dirty']}` |
| Пары / индивидуальные попытки / завершены | {len(rows)} / {2*len(rows)} / {completed} |
| Единственная τ_cal, с | {scale['tau_r_seconds']} |
| Численная сходимость | {convergence_ok} ({len(conv)} расчётов) |

| Смещение, см | Задержка, с | RMS t_post, % (основная) | RMS t_event, % (диагностика) | Завершены |
|---|---|---|---|---|
{table}

Калибровка: A, W₀=0,1247 м, смещение 0, задержка 0, порог 1 мм; τ_cal=11,432/s_A_quad.
Для группы (0,0) без этой точки: RMS t_post={groups[0]['rms_post_pct_excluding_calibration']}%, N={groups[0]['n_post_excluding_calibration']}.
Одна шкала используется для всех ширин, смещений, задержек и расчётов сходимости.
Опубликованные времена сохранены без изменения. Основная метрика — время ПОСЛЕ включения ECCD.
Более близкое совпадение времени ОТ НАЧАЛА не заменяет основной результат и не устраняет расхождение.

## Материалы для физика

- `table2_comparison.csv`: все 60 пар, оба времени, signed errors, статусы, флаг калибровки.
- `groups.csv`: шесть групп, N и RMS с калибровочной точкой и без неё.
- `control_trajectories.png`, `group_errors.png`: контрольные траектории и сравнение ошибок.
- `convergence.csv`, `convergence_checks.json`: шаги, допуски, W при включении и время события.
- `pairs/`: первичные траектории, диагностика RHS, настройки сегментов и причины статусов.
- `free_rhs.csv`, `free_trajectory.csv`: свободная ветвь без ECCD.
- Альтернативы физических конвенций и чувствительность к порогу: отдельная приёмка 1Б.

Калиброванные секунды не являются независимым предсказанием. Гауссова модель смещения,
экстраполяция профилей при малых W и фиксированное равновесие остаются ограничениями.
Вопросы Q06–Q08: независимая шкала времени, пространственное перекрытие ECCD и трактовка
задержки. Теоретическое объяснение и научное закрытие этапа — отдельное решение физика.

Воспроизведение: `python -m gardenia.cli mre-extended --config configs/mre_pair.yaml --out results/another_1c`.
''',encoding='utf-8')
    return numerical_ok
