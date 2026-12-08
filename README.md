# Gardenia

**Gardenia** is a research framework for **uncertainty-aware offline reinforcement learning in tokamak plasma control**. It focuses on stabilizing magnetic confinement discharges (tearing-mode / NTM avoidance and kinetic profile control) while eliminating high-frequency actuator chattering and unsafe out-of-distribution control jumps.

## Core Problem
Standard offline RL policies applied to plasma control face two competing failure modes:
1. **Control Chattering ("Bicycle Effect"):** Unregularized policies generate rapid, high-frequency actuator oscillations that wear down magnetic coils and heating/current-drive systems.
2. **Phase Lag Under Fixed Smoothing:** Static action smoothing suppresses chattering during steady-state operation but introduces dangerous response lag during fast MHD instabilities and regime transitions.

## Methodology: Dual-Anchor Conformal Shrinkage
Gardenia resolves the smoothness–responsiveness trade-off by adapting action regularization to calibrated uncertainty and proximity to physical stability limits:
* **Uncertainty- & Physics-Modulated Smoothness ($\sigma_t$):** Dynamically adjusts temporal action smoothing based on conformal prediction interval width and physical criticality precursors ($\beta_N$, Greenwald density fraction $f_G$, safety factor $q_{95}$, and magnetic island growth rate).
* **Physics-Anchored Shrinkage:** Adaptively shrinks learned RL actions toward a trusted physics-based baseline stabilizer ($a_t^{\text{phys}}$) when conformal uncertainty widens or the discharge enters out-of-distribution states.

## Validation & Simulation Stack
* **Closed-Loop Transport Simulation:** Nonlinear 1D tokamak plasma transport modeling via **TORAX / Gym-TORAX** to benchmark stability margins, phase-lag delay, and actuator smoothness under perturbations.
* **Offline Discharge Datasets:** Historical tokamak trajectories (**DIII-D / RL4F**) for evaluating out-of-distribution safety, conformal coverage, and policy reliability before closed-loop deployment.

## Repository Layout (Planned)

```text
gardenia/
├── configs/                  # Plasma scenarios, conformal thresholds, and agent configs
├── src/
│   ├── envs/                 # Gym-TORAX wrappers and precursor extractors (β_N, f_G, q_95)
│   ├── baselines/            # Physics-based reference controllers (a_phys) and standard offline RL
│   ├── uncertainty/          # Conformal prediction intervals and OOD state detectors
│   ├── agents/               # Offline RL policies with Dual-Anchor Conformal Shrinkage
│   └── metrics.py            # Chattering index, phase lag, disruption rate, and conformal coverage
├── scripts/                  # Offline training, closed-loop TORAX evaluation, and figure generation
└── README.md

```

## Численное ядро этапа 1А

Текущая программная работа следует [ТЗ v1.2](docs/TZ_v1.2/Gardenia_C01_v1.2/Gardenia_Cycle_01_Independent_Developer_TZ_v1.2.md).
Реализован синтетический эксперимент `GDN-C01-SYNTH-001` и проверка экспоненциальной траектории.
Физический эксперимент магнитного острова относится к следующим этапам 1Б и 1В с отдельной приёмкой.

### Установка

Поддерживаемая версия — **Python 3.12**. Точные версии прямых и транзитивных зависимостей находятся в `requirements-lock.txt`.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-lock.txt
python -m pip install --no-deps --no-build-isolation -e .
python -m pytest -q
```

На Windows окружение активируется командой `.venv\Scripts\activate`.
Установка загружает зависимости. Расчёты выполняются локально на CPU, графики строятся через Agg.

### Архитектура

```mermaid
flowchart LR
    YAML["YAML"] --> Config["config.py — проверка входов"]
    Config --> Experiment["experiment.py — запуск и сходимость"]
    Model["ScalarModel — производная dw/ds"] --> Solver["solvers.py — RK45 и событие"]
    Experiment --> Solver
    Solver --> Result["SolveResult — траектория и статус"]
    Result --> Metrics["metrics.py — времена и отношение"]
    Result --> Plot["plotting.py — график Agg"]
    Metrics --> Files["CSV / JSON / YAML / PNG"]
    Plot --> Files
```

| Файл | Ответственность |
|---|---|
| `physics/base.py` | Контракт `model(s, w) -> dw_ds` |
| `physics/synthetic.py` | Линейное убывание, экспонента, постоянное состояние и рост; аналитические эталоны |
| `solvers.py` | Настройки, проверка значений, RK45, нисходящее терминальное событие и выборка решения |
| `validation.py` | Проверка числовых скаляров на тип, конечность и знак |
| `config.py` | Безопасная загрузка YAML, проверка полей и явный реестр моделей |
| `metrics.py` | Статусы, времена событий, отношение A/B и ошибка относительно аналитики |
| `experiment.py` | Запуски пары, независимые серии сходимости, экспорт и метаданные |
| `plotting.py` | График траекторий с порогом и событиями |
| `cli.py` | Команды `run` и `convergence`, коды завершения |

### Запуск экспериментов

Из корня репозитория после установки:

```bash
python -m gardenia.cli run --config configs/synthetic_pair.yaml --out results/synthetic_pair
python -m gardenia.cli run --config configs/synthetic_exponential.yaml --out results/synthetic_exponential
python -m gardenia.cli convergence --config configs/synthetic_pair.yaml --out results/convergence_linear
python -m gardenia.cli convergence --config configs/synthetic_exponential.yaml --out results/convergence_exponential
```

Каждый запуск требует нового каталога результата. Для повторения выберите другой путь `--out`.
Два конкурирующих запуска в один каталог разрешаются атомарным созданием каталога — продолжает только первый.

| Опыт | Аналитический результат |
|---|---|
| Линейная пара | `s_A = 8`, `s_B = 4`, `R = 2` |
| Экспонента | Для обеих контрольных траекторий `s* = 2 ln(10) ≈ 4.605170186`, `R = 1` |

Обычный запуск сохраняет `config_resolved.yaml`, `trajectory_A.csv`, `trajectory_B.csv`,
`metrics.json`, `metadata.json` и `trajectories.png`.
Серия сходимости сохраняет конфигурацию, `convergence.csv` и метаданные.
Изменяются по одному `rtol`, `atol_m`, `max_step_norm`, число точек вывода; добавляется совместный точный запуск.
CSV включает индивидуальные времена, аналитические ошибки траекторий, отношение A/B и все настройки.

### Контракт и обработка ошибок

```python
from gardenia import SolverSettings, solve
from gardenia.physics.synthetic import ConstantDecay

settings = SolverSettings(w0_m=0.09, w_stop_m=0.01, s_end=20)
result = solve(ConstantDecay(k=0.01), settings)
print(result.status, result.stop_s)
```

| Ситуация | Результат |
|---|---|
| Достигнут порог | `event_reached`, время и последняя точка взяты из события SciPy |
| Достигнут горизонт | `horizon_reached`, `stop_s = None`, CLI завершается с кодом 0 |
| Отказ интегратора | `solver_failed`, диагностика и траектория только на доступном интервале; CLI возвращает 1 |
| Исключение модели или некорректная производная | `solver_failed`; сохраняется известная начальная точка и сообщение, поскольку SciPy при исключении callback не возвращает частичное решение |
| Некорректные входы | `ValueError` до интегрирования; CLI возвращает 1 |
| Для A/B отсутствует событие | Отношение и его ошибка записываются как JSON `null` с объяснением |

Время `s` безразмерно, `w` и `atol_m` заданы в метрах. Число точек вывода управляет только выборкой готового решения.
YAML принимает одно из имён `max_step_s` или `max_step_norm`; в сохранённом конфиге используется `max_step_norm`.
Оба поля одновременно, неизвестные поля и дубли ключей отклоняются.
Допуски ниже внутренней границы SciPy для `rtol` повышаются до `100 * eps`; фактическое значение записывается в результат.
Синтетические функции определены и для отрицательных пробных состояний RK45.

Метаданные содержат версии, UTC-время, метод, фактические настройки и число вычислений производной.
Git commit и признак изменённого checkout сохраняются при доступности Git.
`run_status=running` обозначает незавершённый экспорт; окончательные значения — `complete` или `solver_failed`.

### Проверки для ревью

| Тесты ТЗ | Файл |
|---|---|
| T01–T07, T09–T13; собственная модель и отказ шага интегратора | `tests/test_solvers.py` |
| Валидация YAML и совместимость с исходным конфигом | `tests/test_config.py` |
| T08, T13–T15; экспорт, CLI, защита результатов и серии сходимости | `tests/test_experiments.py` |

Workflow `.github/workflows/tests.yml` устанавливает зафиксированные зависимости и запускает тесты на Python 3.12.
Приёмка этапа 1А проводится по §10 ТЗ с журналами проверок и результатами прогонов.
