"""Stage 1B numerical experiment; no imports from the supplied reference code."""
import csv
from dataclasses import asdict, replace
import hashlib
from importlib.resources import files
import math
from pathlib import Path

import numpy as np
from matplotlib.figure import Figure
from matplotlib.backends.backend_agg import FigureCanvasAgg

from gardenia.experiment import prepare_output, write_json
from gardenia.metrics import pair_metrics, result_metrics
from gardenia.physics.mre import MagneticIsland, ThresholdContinuation, quadrature_time
from gardenia.plotting import plot_trajectories
from gardenia.solvers import solve

from gardenia.mre_config import DATA_VERSION, MODEL_VERSION


def table_data(*, full=False):
    raw = files('gardenia').joinpath('data/table2.csv').read_bytes()
    rows = [{k: float(v) for k, v in row.items()} for row in csv.DictReader(raw.decode().splitlines())]
    keys = {(r['w0_m'], r['offset_m'], r['delay_seconds']) for r in rows}
    expected = {(w, o, d) for w in (.1134,.1247,.135,.145,.1553,.1654,.1749,.1853,.1952,.2047)
                for o in (0,.01,.02) for d in (0,2)}
    if keys != expected or len(rows) != 60 or any(not math.isfinite(v) for r in rows for v in r.values()):
        raise ValueError('Invalid Table 2: expected 60 unique finite cases')
    if any(r['tA_pub_seconds'] <= 0 or r['tB_pub_seconds'] <= 0 for r in rows):
        raise ValueError('Published times must be positive')
    selected = rows if full else [r for r in rows if r['offset_m'] == r['delay_seconds'] == 0]
    return selected, hashlib.sha256(raw).hexdigest()


def write_csv(path, rows):
    with path.open('w', newline='', encoding='utf-8') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def evaluate(config):
    results, metrics, models = {}, {}, {}
    for name in ('A', 'B'):
        model = MagneticIsland(config.physics, name)
        adapter = ThresholdContinuation(model, config.solver.w_stop_m)
        result = solve(adapter, config.solver)
        # The comparison is numerical quadrature, not an analytical solution.
        try:
            qtime = quadrature_time(model, config.solver)
            qmessage = None
        except ValueError as error:
            qtime, qmessage = None, str(error)
        qerror = abs(result.stop_s/qtime - 1) if result.stop_s is not None and qtime is not None else None
        results[name], models[name] = result, model
        metrics[name] = {
            **result_metrics(result), 'quadrature_time_s': qtime,
            'quadrature_relative_error': qerror, 'quadrature_unavailable_reason': qmessage,
            'continuation_calls': adapter.calls_below_threshold,
            'w_at_on_m': config.solver.w0_m, 's_on': 0.0,
            'tau_r_seconds': None, 'tau_source': 'none',
            't_event_seconds': None, 't_post_seconds': None,
        }
    pair = pair_metrics(results['A'], results['B'])
    return results, models, {'experiment_id': config.experiment_id, 'kind': 'mre',
                            'scenarios': metrics, **pair}


def provenance(config):
    _, digest = table_data()
    p = config.physics
    return {'model_version': MODEL_VERSION, 'data_version': DATA_VERSION,
            'data_sha256': digest, 'tau_source': 'none', 'tau_r_seconds': None,
            'eccd_convention': 'normalized_index_divided_by_rs',
            'D_units': '1/m', 'time_units': 'dimensionless s',
            'rs_m': p.rs, 'Btheta_T': p.btheta, 'epsilon': p.epsilon,
            'Lq_m': p.lq, 'Lp_m': p.lp, 'physics': asdict(p),
            'continuation': 'F(Wstop) only for trial W<Wstop',
            'quadrature_monotonicity_check': '2049 nodes per continuous interval plus integrand checks'}


def save_pair(config, out):
    directory, info = prepare_output(config, out)
    info.update(provenance(config))
    write_json(directory/'metadata.json', info)
    results, models, metrics = evaluate(config)
    for name, result in results.items():
        rows = [{'s': float(s), 'w_m': float(w), **models[name].diagnostics(float(w))}
                for s, w in zip(result.s, result.w_m)]
        write_csv(directory/f'trajectory_{name}.csv', rows)
    write_json(directory/'metrics.json', metrics)
    p, s = config.physics, config.solver
    plot_trajectories(results, directory/'trajectories.png',
                      f'MRE v1.2: {p.epsilon_mode}/{p.lengths_mode}/C_I={p.current_factor:g}\n'
                      f'rtol={s.rtol:g}, atol={s.atol_m:g} м, max_step={s.max_step_norm:g}; s=t/τᵣ')
    info.update(run_status='solver_failed' if any(r.status == 'solver_failed' for r in results.values()) else 'complete',
                scenarios=metrics['scenarios'])
    write_json(directory/'metadata.json', info)
    return metrics


def convergence_cases(base):
    yield 'base', None, base
    for field, values in (
        ('rtol', (1e-5,1e-7,1e-9,1e-11)),
        ('atol_m', (1e-5,1e-7,1e-9,1e-11)),
        ('max_step_norm', (1e-3,1e-4,1e-5)),
        ('w_stop_m', (.002,.001,.0005,.0001)),
    ):
        for value in values:
            yield field, value, replace(base, **{field: value})
    yield 'joint_fine', None, replace(base, rtol=1e-10, atol_m=1e-12, max_step_norm=1e-5)


def summary_errors(rows):
    values = [r['error_pct'] for r in rows if r['error_pct'] is not None]
    return dict(expected=len(rows), completed=len(values),
                rms_pct=math.sqrt(sum(v*v for v in values)/len(values)) if values else None,
                max_abs_pct=max(map(abs, values)) if values else None,
                within_5=sum(abs(v) <= 5 for v in values))


def pair_row(config, published, metrics):
    a, b = metrics['scenarios']['A'], metrics['scenarios']['B']
    ratio = metrics['ratio_A_over_B']
    ref = published['tA_pub_seconds']/published['tB_pub_seconds']
    row = {**published, **asdict(config.physics), 's_A': a['stop_s'], 's_B': b['stop_s'],
           'ratio_model': ratio, 'ratio_pub': ref,
           'error_pct': 100*(ratio/ref-1) if ratio is not None else None}
    for name, result in (('A', a), ('B', b)):
        for key in ('status','nfev','message','quadrature_time_s','quadrature_relative_error',
                    'quadrature_unavailable_reason','continuation_calls'):
            row[f'{key}_{name}'] = result[key]
    return row


def study(config, out):
    directory, info = prepare_output(config, out)
    info.update(provenance(config))
    write_json(directory/'metadata.json', info)
    published, _ = table_data()
    control = save_pair(config, directory/'control')
    primary, alternatives, convergence = [], [], []
    for label, physics in (
        ('base', config.physics),
        ('local_q_gradient', replace(config.physics, epsilon_mode='local', lengths_mode='q_gradient', current_factor=1.0)),
        ('global_q_gradient', replace(config.physics, epsilon_mode='global', lengths_mode='q_gradient', current_factor=1.0)),
        ('double_current', replace(config.physics, epsilon_mode='local', lengths_mode='unit_m', current_factor=2.0)),
    ):
        for record in published:
            case = replace(config, physics=physics, solver=replace(config.solver, w0_m=record['w0_m']))
            metrics = save_pair(case, directory/'pairs'/label/f"w_{record['w0_m']:.4f}")
            row = pair_row(case, record, metrics)
            alternatives.append({'variant': label, **row})
            if label == 'base':
                primary.append(row)
    for field, value, settings in convergence_cases(config.solver):
        _, _, metrics = evaluate(replace(config, solver=settings))
        for name, result in metrics['scenarios'].items():
            convergence.append({'scenario': name, 'varied_parameter': field, 'value': value,
                                **asdict(settings), **{k:v for k,v in result.items() if k != 'settings'},
                                'ratio_A_over_B': metrics['ratio_A_over_B']})
    write_csv(directory/'table2_comparison.csv', primary)
    write_csv(directory/'alternatives.csv', alternatives)
    write_csv(directory/'convergence.csv', convergence)
    # Free branch is a diagnostic, not a suppression acceptance target.
    free_model = MagneticIsland(config.physics, 'A', on=False)
    free_adapter = ThresholdContinuation(free_model, config.solver.w_stop_m)
    free = solve(free_adapter, replace(config.solver, w0_m=.1247, s_end=.02))
    write_csv(directory/'free_trajectory.csv', [{'s':float(s),'w_m':float(w)} for s,w in zip(free.s,free.w_m)])
    write_csv(directory/'free_rhs.csv', [{'w_m':float(w),'dw_ds':free_model(0,float(w))}
                                       for w in np.linspace(config.solver.w_stop_m,.2047,501)])
    figure = Figure(figsize=(8,5), layout='constrained')
    FigureCanvasAgg(figure)
    axis = figure.subplots()
    axis.plot([r['w0_m'] for r in primary], [r['ratio_model'] if r['ratio_model'] is not None else np.nan for r in primary], 'o-', label='Рабочая MRE')
    axis.plot([r['w0_m'] for r in primary], [r['ratio_pub'] for r in primary], 's--', label='Таблица 2 публикации')
    axis.set(xlabel='Начальная полная ширина W₀ (м)', ylabel='R = s_A / s_B', title='Этап 1Б: 10 пар, смещение 0, включение сразу')
    axis.legend(); axis.grid(alpha=.2)
    figure.savefig(directory/'ratios.png', dpi=160)
    required = [r for r in convergence if r['varied_parameter'] in ('base','joint_fine')]
    numerical_ok = all(r['status']=='event_reached' and r['quadrature_relative_error'] is not None
                       and r['quadrature_relative_error']<=1e-5 for r in required)
    numerical_ok &= all(r[f'status_{n}']=='event_reached' and r[f'quadrature_relative_error_{n}'] is not None
                        and r[f'quadrature_relative_error_{n}']<=1e-5 for r in primary for n in ('A','B'))
    base_ratio = control['ratio_A_over_B']
    threshold_ratios = {r['value']:r['ratio_A_over_B'] for r in convergence if r['varied_parameter']=='w_stop_m'}
    sensitivity = (abs(threshold_ratios[.002]-threshold_ratios[.0001])/base_ratio
                   if base_ratio is not None and all(v is not None for v in threshold_ratios.values()) else None)
    summary = {'primary':summary_errors(primary), 'numerical_acceptance':bool(numerical_ok),
               'convergence_attempts':len(convergence),
               'convergence_failures':sum(r['status']=='solver_failed' for r in convergence),
               'threshold_ratio_change':sensitivity, 'threshold_diagnostic_flag':sensitivity is None or sensitivity>.005,
               'control':control, 'free_branch':{**result_metrics(free),'continuation_calls':free_adapter.calls_below_threshold},
               'limitations':['Working conventions; in-sample agreement only', 'No independent time scale; no seconds predicted', 'No RL or plasma validation']}
    write_json(directory/'summary.json', summary)
    failures = sum(r[f'status_{n}']=='solver_failed' for r in alternatives for n in ('A','B')) + summary['convergence_failures'] + (free.status=='solver_failed')
    info.update(run_status='solver_failed' if failures else 'complete', numerical_acceptance=bool(numerical_ok), failures=failures)
    write_json(directory/'metadata.json', info)
    p = summary['primary']
    (directory/'report.md').write_text(f'''# Gardenia — результаты этапа 1Б

| Поле | Результат |
|---|---|
| Версия модели | Рабочая MRE из ТЗ v1.2 |
| Коммит / изменённое дерево | `{info['git_commit']}` / `{info['git_dirty']}` |
| Основные пары | {p['completed']}/{p['expected']} |
| RMS ошибки R к публикации, % | {p['rms_pct']} |
| Максимальная ошибка R, % | {p['max_abs_pct']} |
| Отношения в пределах 5% | {p['within_5']} |
| Численные критерии base/fine и 10 пар | {bool(numerical_ok)} |
| Расчёты сходимости | {len(convergence)} |
| Изменение R по порогам, доля | {sensitivity} |
| Диагностический флаг порога | {summary['threshold_diagnostic_flag']} |

Основная серия: 10 пар, нулевое смещение, ECCD включён сразу. Дополнительно выполнены три альтернативы (30 пар).
Сравнение RK45 проводится с независимой квадратурой нашей RHS, разбитой в W=2d(W).
Проверка отрицательности RHS использует плотную сетку и проверки узлов квадратуры; это численная диагностика.

Первичные траектории, диагностика, параметры и графики каждого случая — в `control/` и `pairs/`.
`table2_comparison.csv` содержит 10 основных пар; `alternatives.csv` — 40 пар вместе с базой;
`convergence.csv` — 34 строки. Свободная ветвь сохранена отдельно.

Все времена нормированы. Неизвестная независимая τᵣ не заменена калибровкой.
Конвенции ε, ECCD, Lq/Lp и Bθ остаются рабочими гипотезами. Согласие на данных выбора модели
не является независимой физической валидацией. Формальная приёмка и научное заключение — за ревьюером и физиком.

Воспроизведение: `python -m gardenia.cli mre-study --config configs/mre_pair.yaml --out results/another_1b`.
''', encoding='utf-8')
    return bool(numerical_ok) and not failures
