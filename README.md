
Gardenia

Gardenia is a research framework for uncertainty-aware offline reinforcement learning in tokamak plasma control. It focuses on stabilizing magnetic confinement discharges (tearing-mode / NTM avoidance and kinetic profile control) while eliminating high-frequency actuator chattering and unsafe out-of-distribution control jumps.

Core Problem

Standard offline RL policies applied to plasma control face two competing failure modes:

1. Control Chattering ("Bicycle Effect"): Unregularized policies generate rapid, high-frequency actuator oscillations that wear down magnetic coils and heating/current-drive systems.
2. Phase Lag Under Fixed Smoothing: Static action smoothing suppresses chattering during steady-state operation but introduces dangerous response lag during fast MHD instabilities and regime transitions.

Methodology: Dual-Anchor Conformal Shrinkage

Gardenia resolves the smoothness–responsiveness trade-off by adapting action regularization to calibrated uncertainty and proximity to physical stability limits:

· Uncertainty- & Physics-Modulated Smoothness ($\sigma_t$): Dynamically adjusts temporal action smoothing based on conformal prediction interval width and physical criticality precursors ($\beta_N$, Greenwald density fraction $f_G$, safety factor $q_{95}$, and magnetic island growth rate).
· Physics-Anchored Shrinkage: Adaptively shrinks learned RL actions toward a trusted physics-based baseline stabilizer ($a_t^{\text{phys}}$) when conformal uncertainty widens or the discharge enters out-of-distribution states.

Validation & Simulation Stack

· Closed-Loop Transport Simulation: Nonlinear 1D tokamak plasma transport modeling via TORAX / Gym-TORAX to benchmark stability margins, phase-lag delay, and actuator smoothness under perturbations.
· Offline Discharge Datasets: Historical tokamak trajectories (DIII-D / RL4F) for evaluating out-of-distribution safety, conformal coverage, and policy reliability before closed-loop deployment.

Numerical Core of Stage 1A

The current software work follows the TZ v1.2.
A synthetic experiment GDN-C01-SYNTH-001 and an exponential trajectory check have been implemented.
The physical magnetic island experiment belongs to the subsequent stages 1B and 1C with separate acceptance.

Installation

The supported version is Python 3.12. Exact versions of direct and transitive dependencies are located in requirements-lock.txt.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-lock.txt
python -m pip install --no-deps --no-build-isolation -e .
python -m pytest -q
```

On Windows, the environment is activated with the command .venv\Scripts\activate.
Installation downloads dependencies. Computations are performed locally on CPU, and plots are built via Agg.

Architecture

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

File Responsibility
physics/base.py Contract model(s, w) -> dw_ds
physics/synthetic.py Linear decay, exponential, constant state, and growth; analytical references
solvers.py Settings, value validation, RK45, descending terminal event, and solution sampling
validation.py Validation of numerical scalars for type, finiteness, and sign
config.py Safe YAML loading, field validation, and explicit model registry
references.py Optional analytical evidence; independent event and trajectory callbacks
metrics.py Statuses, event times, A/B ratio, and error relative to analytics
experiment.py Paired runs, independent convergence series, export, and metadata
plotting.py Trajectory plot with threshold and events
cli.py Commands run and convergence, exit codes

Running Experiments

From the repository root after installation:

```bash
python -m gardenia.cli run --config configs/synthetic_pair.yaml --out results/synthetic_pair
python -m gardenia.cli run --config configs/synthetic_exponential.yaml --out results/synthetic_exponential
python -m gardenia.cli convergence --config configs/synthetic_pair.yaml --out results/convergence_linear
python -m gardenia.cli convergence --config configs/synthetic_exponential.yaml --out results/convergence_exponential
```

Each run requires a new result directory. To repeat, choose a different --out path.
Two competing runs into the same directory are resolved by atomic directory creation — only the first continues.

Experiment Analytical result
Linear pair s_A = 8, s_B = 4, R = 2
Exponential For both control trajectories s* = 2 ln(10) ≈ 4.605170186, R = 1

A regular run saves config_resolved.yaml, trajectory_A.csv, trajectory_B.csv,
metrics.json, metadata.json, and trajectories.png.
A convergence series saves the configuration, convergence.csv, and metadata.
One of rtol, atol_m, max_step_norm, the number of output points is varied; a joint exact run is added.
The CSV includes individual times, analytical trajectory errors, the A/B ratio, and all settings.

Contract and Error Handling

```python
from gardenia import SolverSettings, solve
from gardenia.physics.synthetic import ConstantDecay

settings = SolverSettings(w0_m=0.09, w_stop_m=0.01, s_end=20)
result = solve(ConstantDecay(k=0.01), settings)
print(result.status, result.stop_s)
```

Situation Result
Threshold reached event_reached, time and last point taken from the SciPy event
Horizon reached horizon_reached, stop_s = None, CLI exits with code 0
Integrator failure solver_failed, diagnostics and trajectory only on the available interval; CLI returns 1
Model exception or invalid derivative solver_failed; the known initial point and message are saved, since SciPy does not return a partial solution when a callback raises
Invalid inputs ValueError before integration; CLI returns 1
No event for A/B Ratio and its error are recorded as JSON null with an explanation

Time s is dimensionless, w and atol_m are specified in meters. The number of output points controls only the sampling of the completed solution.
YAML accepts one of the names max_step_s or max_step_norm; the saved configuration uses max_step_norm.
Both fields simultaneously, unknown fields, and duplicate keys are rejected.
Tolerances below the internal SciPy bound for rtol are raised to 100 * eps; the actual value is recorded in the result.
Synthetic functions are also defined for negative trial states of RK45.

Metadata contains versions, UTC time, method, actual settings, and the number of derivative evaluations.
Git commit and the modified-checkout flag are saved when Git is available.
run_status=running denotes an incomplete export; final values are complete or solver_failed.

Model Without an Analytical Solution (CR-001)

The full pipeline accepts a model factory via ProgrammaticScenario. The model contract is
only __call__(s, w) -> float. A new instance is created for each run.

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

Case Behavior
No reference provided Times, A/B ratio, statuses, and export are available; comparison fields are null in JSON and empty cells in CSV
Reference provided AnalyticalReference(event_time=..., trajectory=...) from gardenia.references; each callback is optional, and the object is passed as reference= of the scenario
Invalid reference The callback exception propagates; a non-finite/non-positive time or an invalid trajectory array raises ValueError; this is not a missing reference
Standard synthetic YAML The Scenario.build_reference() adapter provides the previous analytics automatically

The event_time(w0, w_stop) callback returns a positive time or None if there is no event.
The trajectory(s_array, w0) callback returns a finite array of widths of the same shape, in meters.
ScalarModel and RK45 do not depend on these callbacks. Detection of analytical methods on a user model is not performed.

In the saved configuration of a programmatic scenario, the model name, parameters, and source: python_api are recorded.
This is a description of the run: reproducing it requires the same Python factory code and explicit creation of the configuration.
YAML does not load factories or callbacks, and load_config rejects such entries; the YAML registry remains synthetic.
The physical MRE configuration still belongs to Stage 1B.

Review Checks

TZ Tests File
T01–T07, T09–T13; custom model and integrator step failure tests/test_solvers.py
YAML validation and compatibility with the original config tests/test_config.py
T08, T13–T15; export, CLI, result protection, and convergence series tests/test_experiments.py
CR01-T01–T03; model without analytics, partial references and their errors tests/test_optional_references.py

CR01-T04 is verified by repeating the existing synthetic tests; tolerances T01–T15 are preserved.

Primary Acceptance Materials (CR-002)

The workflow .github/workflows/tests.yml installs pinned dependencies on Python 3.12,
checks checkout cleanliness, and tests the specific SHA of the PR branch (not a temporary merge commit).
It then performs two baseline runs and two convergence series, validates the files with the script
scripts/acceptance_1a.py, and publishes the artifact acceptance-1a-<SHA> with a 90-day retention period.

In GitHub Actions, select a successful run for the desired SHA,
then Artifacts → acceptance-1a-<SHA>. The archive contains 18 primary files,
pytest.log, and acceptance_report.md with a summary, SHA, environment, commands, and a CI link.
Downloading the artifact may require signing in to GitHub. Before the retention period expires, save the archive for long-term acceptance.

Local reproduction: use a separate clean checkout of the pinned commit and a new Python 3.12 environment,
install dependencies according to the "Installation" section. In Bash/Zsh, run:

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

New directories are mandatory. The validator requires git_dirty: false, matching SHA and versions,
CSV/JSON consistency, 26 rows per series, and compliance with the tolerances from CR-002.
Results remain outside Git; formal closure of 1A is a reviewer's decision based on the materials, not an automatic test status.
## Этап 1Б — магнитный остров (MRE)

Реализация следует [ТЗ v1.2, §§11–13](docs/TZ_v1.2/Gardenia_C01_v1.2/Gardenia_Cycle_01_Independent_Developer_TZ_v1.2.md).
Рабочая модель реализована независимо: production-код не импортирует контрольный `cycle1_mre.py`.
Сравниваются A (фиксированный профиль ECCD) и B (профиль зависит от текущей полной ширины W).

```mermaid
flowchart LR
    YAML["mre_pair.yaml"] --> Model["MRE: геометрия, профили, три вклада"]
    Model --> Adapter["Численное продолжение F(Wstop)"]
    Adapter --> RK["Общий RK45 из 1А"]
    Model --> Quad["Квадратура 1/−F с разбиением"]
    RK --> Compare["Времена, 10 пар, альтернативы, сходимость"]
    Quad --> Compare
    Data["Таблица 2: неизменные исходные данные"] --> Compare
    Compare --> Export["CSV, JSON, YAML, PNG, отчёт"]
```

| Компонент | Назначение |
|---|---|
| `physics/mre.py` | Физическая RHS, диагностика, явно отдельное численное продолжение, квадратура |
| `mre_config.py` | Строгая конфигурация мгновенного центрированного опыта 1Б |
| `mre_experiment.py` | Основная серия, три альтернативы, сходимость, свободная ветвь и отчёт |
| `data/table2.csv` | Копия исходной таблицы из комплекта v1.2; SHA-256 сохраняется в метаданных |
| `tests/test_mre.py` | M01–M07, сравнение с контрольными результатами, экспорт и недопустимые входы |

После установки по разделу Installation:

```bash
python -m gardenia.cli run --config configs/mre_pair.yaml --out results/mre_control
python -m gardenia.cli mre-study --config configs/mre_pair.yaml --out results/acceptance_1b
python -m pytest -q
```

`run` сохраняет пару с диагностическими столбцами: j₀, d, I_CD, η_CD, перекрытие,
три вклада D (м⁻¹) и dW/ds. В метаданных — конвенции, версия модели/данных,
SHA исходной таблицы, настройки, nfev и число пробных вызовов продолжения.
Во всех результатах s безразмерно, W в метрах; τᵣ и времена в секундах — null.

| Результат `mre-study` | Содержание |
|---|---|
| `control/` | Контроль W₀=0.1247 м, порог 0.001 м |
| `pairs/` | Траектории, графики, конфигурации и диагностика всех 40 пар |
| `table2_comparison.csv` | 10 основных пар при нулевом смещении и мгновенном включении |
| `alternatives.csv` | База + три альтернативы ε/Lq/Lp/C_I, 40 пар вместе с базой |
| `convergence.csv` | 17 конфигураций × 2 сценария: отдельные rtol, atol, max_step, Wstop и joint_fine |
| `free_rhs.csv`, `free_trajectory.csv` | Свободная ветвь без ECCD; отдельная научная диагностика |
| `ratios.png`, `summary.json`, `report.md` | Сравнение с публикацией, численные критерии, ограничения и происхождение |

Для квадратуры проверяется F<0 на 2049 узлах каждого непрерывного интервала и в узлах интегрирования.
Это численная диагностика возможных равновесий; при неубывающей ветви эталон явно недоступен.
Интеграл разбивается при W=2d(W), разрыв η не сглаживается. Пробные W ниже порога получают F(Wstop)
только в адаптере; физическая RHS не вызывается при W≤0. Состояние траектории не обрезается.

Численная приёмка проверяет ошибку каждого времени RK45/quad ≤1e−5 для основной серии и base/joint_fine.
M06 дополнительно сравнивает отношения с отдельным контрольным расчётом в допуске 2e−5.
Чувствительность отношения к порогам 0.002–0.0001 м отмечается отдельным флагом при превышении 0.5%.
Согласие с публикацией и попадание в 5% не используются для подгонки коэффициентов и не являются критерием программного успеха.
При численном отказе или невыполнении численных критериев `mre-study` возвращает ненулевой код;
пропуски сохраняются как null/пустые ячейки, не заменяются горизонтом или нулём.

Ориентир квадратуры рабочей модели: s_A≈0.0111885566691, s_B≈0.00697954564173, R≈1.60304943093.
Опубликованное отношение 11.432/7.067≈1.61765954436 — отдельная метрика сравнения.
Параметры local/unit_m/C_I=1 остаются рабочими конвенциями. Согласие на исходной серии,
использованной при выборе конвенций, не является независимой валидацией реальной плазмы.

CI выполняет тесты 1А/1Б и публикует `acceptance-1b-<SHA>` с результатами и журналом pytest (90 дней).
Конфигурация 1Б намеренно не включает секундную калибровку и задержку: полная серия 60 пар,
точная стыковка включения и M08–M12 относятся к следующему этапу 1В. RL не входит в цикл 1.
