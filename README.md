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

## Numerical Core of Stage 1A

The current software work follows the [TZ v1.2](docs/TZ_v1.2/Gardenia_C01_v1.2/Gardenia_Cycle_01_Independent_Developer_TZ_v1.2.md).
A synthetic experiment `GDN-C01-SYNTH-001` and an exponential trajectory check have been implemented.
The physical magnetic island experiment belongs to the subsequent stages 1B and 1C with separate acceptance.

### Installation

The supported version is **Python 3.12**. Exact versions of direct and transitive dependencies are located in `requirements-lock.txt`.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-lock.txt
python -m pip install --no-deps --no-build-isolation -e .
python -m pytest -q
```

On Windows, the environment is activated with the command `.venv\Scripts\activate`.
Installation downloads dependencies. Computations are performed locally on CPU, and plots are built via Agg.

### Architecture

```mermaid
flowchart LR
    YAML["YAML"] --> Config["config.py — input validation"]
    Config --> Experiment["experiment.py — launch and convergence"]
    Model["ScalarModel — derivative dw/ds"] --> Solver["solvers.py — RK45 and event"]
    Experiment --> Solver
    Solver --> Result["SolveResult — trajectory and status"]
    Result --> Metrics["metrics.py — times and ratio"]
    Result --> Plot["plotting.py — Agg plot"]
    Metrics --> Files["CSV / JSON / YAML / PNG"]
    Plot --> Files
```

| File | Responsibility |
|---|---|
| `physics/base.py` | Contract `model(s, w) -> dw_ds` |
| `physics/synthetic.py` | Linear decay, exponential, constant state, and growth; analytical references |
| `solvers.py` | Settings, value validation, RK45, descending terminal event, and solution sampling |
| `validation.py` | Validation of numerical scalars for type, finiteness, and sign |
| `config.py` | Safe YAML loading, field validation, and explicit model registry |
| `references.py` | Optional analytical evidence; independent event and trajectory callbacks |
| `metrics.py` | Statuses, event times, A/B ratio, and error relative to analytics |
| `experiment.py` | Paired runs, independent convergence series, export, and metadata |
| `plotting.py` | Trajectory plot with threshold and events |
| `cli.py` | Commands `run` and `convergence`, exit codes |

### Running Experiments

From the repository root after installation:

```bash
python -m gardenia.cli run --config configs/synthetic_pair.yaml --out results/synthetic_pair
python -m gardenia.cli run --config configs/synthetic_exponential.yaml --out results/synthetic_exponential
python -m gardenia.cli convergence --config configs/synthetic_pair.yaml --out results/convergence_linear
python -m gardenia.cli convergence --config configs/synthetic_exponential.yaml --out results/convergence_exponential
```

Each run requires a new result directory. To repeat, choose a different `--out` path.
Two competing runs into the same directory are resolved by atomic directory creation — only the first continues.

| Experiment | Analytical result |
|---|---|
| Linear pair | `s_A = 8`, `s_B = 4`, `R = 2` |
| Exponential | For both control trajectories `s* = 2 ln(10) ≈ 4.605170186`, `R = 1` |

A regular run saves `config_resolved.yaml`, `trajectory_A.csv`, `trajectory_B.csv`,
`metrics.json`, `metadata.json`, and `trajectories.png`.
A convergence series saves the configuration, `convergence.csv`, and metadata.
One of `rtol`, `atol_m`, `max_step_norm`, the number of output points is varied; a joint exact run is added.
The CSV includes individual times, analytical trajectory errors, the A/B ratio, and all settings.

### Contract and Error Handling

```python
from gardenia import SolverSettings, solve
from gardenia.physics.synthetic import ConstantDecay

settings = SolverSettings(w0_m=0.09, w_stop_m=0.01, s_end=20)
result = solve(ConstantDecay(k=0.01), settings)
print(result.status, result.stop_s)
```

| Situation | Result |
|---|---|
| Threshold reached | `event_reached`, time and last point taken from the SciPy event |
| Horizon reached | `horizon_reached`, `stop_s = None`, CLI exits with code 0 |
| Integrator failure | `solver_failed`, diagnostics and trajectory only on the available interval; CLI returns 1 |
| Model exception or invalid derivative | `solver_failed`; the known initial point and message are saved, since SciPy does not return a partial solution when a callback raises |
| Invalid inputs | `ValueError` before integration; CLI returns 1 |
| No event for A/B | Ratio and its error are recorded as JSON `null` with an explanation |

Time `s` is dimensionless, `w` and `atol_m` are specified in meters. The number of output points controls only the sampling of the completed solution.
YAML accepts one of the names `max_step_s` or `max_step_norm`; the saved configuration uses `max_step_norm`.
Both fields simultaneously, unknown fields, and duplicate keys are rejected.
Tolerances below the internal SciPy bound for `rtol` are raised to `100 * eps`; the actual value is recorded in the result.
Synthetic functions are also defined for negative trial states of RK45.

Metadata contains versions, UTC time, method, actual settings, and the number of derivative evaluations.
Git commit and the modified-checkout flag are saved when Git is available.
`run_status=running` denotes an incomplete export; final values are `complete` or `solver_failed`.

### Модель без аналитического решения (CR-001)

Полный конвейер принимает фабрику модели через `ProgrammaticScenario`. Контракт модели —
только `__call__(s, w) -> float`. Для каждого расчёта создаётся новый экземпляр.

```python
from gardenia.config import ExperimentConfig, ProgrammaticScenario
from gardenia.experiment import run_experiment, run_convergence
from gardenia.solvers import SolverSettings

class Decay:
    def __init__(self, k):
        self.k = k

    def __call__(self, s, w):
        return -self.k

config = ExperimentConfig(
    experiment_id="RHS-ONLY",
    solver=SolverSettings(w0_m=0.09, w_stop_m=0.01, s_end=20),
    scenarios={
        "A": ProgrammaticScenario("decay", {"k": 0.01}, factory=Decay),
        "B": ProgrammaticScenario("decay", {"k": 0.02}, factory=Decay),
    },
)
run_experiment(config, "results/rhs_only")
run_convergence(config, "results/rhs_only_convergence")
```

| Случай | Поведение |
|---|---|
| Эталон не передан | Времена, отношение A/B, статусы и экспорт доступны; сравнительные поля — `null` в JSON и пустые ячейки CSV |
| Эталон передан | `AnalyticalReference(event_time=..., trajectory=...)` из `gardenia.references`; каждый callback необязателен, объект передаётся как `reference=` сценария |
| Неверный эталон | Исключение callback распространяется; неконечное/неположительное время или некорректный массив траектории вызывают `ValueError`; это не отсутствие эталона |
| Штатный синтетический YAML | Адаптер `Scenario.build_reference()` предоставляет прежнюю аналитику автоматически |

Callback `event_time(w0, w_stop)` возвращает положительное время или `None`, если события нет.
Callback `trajectory(s_array, w0)` возвращает конечный массив ширин той же формы, в метрах.
`ScalarModel` и RK45 не зависят от этих callbacks. Обнаружение аналитических методов у пользовательской модели не выполняется.

В сохранённой конфигурации программного сценария записываются имя модели, параметры и `source: python_api`.
Это описание запуска: для повторения требуется тот же Python-код фабрики и явное создание конфигурации.
YAML не загружает фабрики или callbacks, а `load_config` отклоняет такие записи; реестр YAML остаётся синтетическим.
Физическая конфигурация MRE по-прежнему относится к этапу 1Б.

### Review Checks

| TZ Tests | File |
|---|---|
| T01–T07, T09–T13; custom model and integrator step failure | `tests/test_solvers.py` |
| YAML validation and compatibility with the original config | `tests/test_config.py` |
| T08, T13–T15; export, CLI, result protection, and convergence series | `tests/test_experiments.py` |
| CR01-T01–T03; модель без аналитики, частичные эталоны и их ошибки | `tests/test_optional_references.py` |

CR01-T04 проверяется повтором существующих тестов синтетики; допуски T01–T15 сохранены.

### Первичные материалы приёмки (CR-002)

Workflow `.github/workflows/tests.yml` устанавливает закреплённые зависимости на Python 3.12,
проверяет чистоту checkout и тестирует конкретный SHA ветки PR (не временный merge-коммит).
Затем выполняет два базовых запуска и две серии сходимости, проверяет файлы скриптом
`scripts/acceptance_1a.py` и публикует artifact `acceptance-1a-<SHA>` со сроком хранения 90 дней.

В [GitHub Actions](https://github.com/nsdmlk/Gardenia/actions/workflows/tests.yml) выберите успешный запуск нужного SHA,
затем **Artifacts → acceptance-1a-\<SHA\>**. Архив содержит 18 первичных файлов,
`pytest.log` и `acceptance_report.md` со сводкой, SHA, окружением, командами и ссылкой на CI.
Скачивание артефакта может требовать входа в GitHub. До истечения срока хранения сохраните архив для долгосрочной приёмки.

Локальное воспроизведение: используйте отдельный чистый checkout зафиксированного коммита и новое окружение
Python 3.12, установите зависимости по разделу «Installation». В Bash/Zsh выполните:

```bash
mkdir -p results/acceptance_1a
set -o pipefail
python -m pytest -q 2>&1 | tee results/acceptance_1a/pytest.log
python -m gardenia.cli run --config configs/synthetic_pair.yaml --out results/acceptance_1a/linear
python -m gardenia.cli run --config configs/synthetic_exponential.yaml --out results/acceptance_1a/exponential
python -m gardenia.cli convergence --config configs/synthetic_pair.yaml --out results/acceptance_1a/convergence_linear
python -m gardenia.cli convergence --config configs/synthetic_exponential.yaml --out results/acceptance_1a/convergence_exponential
python scripts/acceptance_1a.py --out results/acceptance_1a
```

Новые каталоги обязательны. Валидатор требует `git_dirty: false`, совпадение SHA и версий,
согласованность CSV/JSON, 26 строк каждой серии и выполнение допусков из CR-002.
Результаты остаются вне Git; формальное закрытие 1А — решение ревьюера по материалам, а не автоматический статус тестов.
