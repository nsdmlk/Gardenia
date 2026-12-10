# Gardenia

Gardenia is a research framework for uncertainty-aware offline reinforcement learning in tokamak plasma control. It focuses on stabilizing magnetic confinement discharges (tearing-mode / NTM avoidance and kinetic profile control) while eliminating high-frequency actuator chattering and unsafe out-of-distribution control jumps.

## Core Problem

Standard offline RL policies applied to plasma control face two competing failure modes:

1. **Control Chattering ("Bicycle Effect"):** Unregularized policies generate rapid, high-frequency actuator oscillations that wear down magnetic coils and heating/current-drive systems.
2. **Phase Lag Under Fixed Smoothing:** Static action smoothing suppresses chattering during steady-state operation but introduces dangerous response lag during fast MHD instabilities and regime transitions.

## Methodology: Dual-Anchor Conformal Shrinkage

Gardenia resolves the smoothness–responsiveness trade-off by adapting action regularization to calibrated uncertainty and proximity to physical stability limits:

* **Uncertainty- & Physics-Modulated Smoothness ($\sigma_t$):** Dynamically adjusts temporal action smoothing based on conformal prediction interval width and physical criticality precursors ($\beta_N$, Greenwald density fraction $f_G$, safety factor $q_{95}$, and magnetic island growth rate).
* **Physics-Anchored Shrinkage:** Adaptively shrinks learned RL actions toward a trusted physics-based baseline stabilizer ($a_t^{\text{phys}}$) when conformal uncertainty widens or the discharge enters out-of-distribution states.

## Validation & Simulation Stack

* **Closed-Loop Transport Simulation:** Nonlinear 1D tokamak plasma transport modeling via TORAX / Gym-TORAX to benchmark stability margins, phase-lag delay, and actuator smoothness under perturbations.
* **Offline Discharge Datasets:** Historical tokamak trajectories (DIII-D / RL4F) for evaluating out-of-distribution safety, conformal coverage, and policy reliability before closed-loop deployment.

## Numerical Core of Stage 1A

The current software work follows the TZ v1.2.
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

### File Responsibility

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

A regular run saves `config_resolved.yaml`, `trajectory_A.csv`, `trajectory_B.csv`, `metrics.json`, `metadata.json`, and `trajectories.png`.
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

### Model Without an Analytical Solution (CR-001)

The full pipeline accepts a model factory via `ProgrammaticScenario`. The model contract is only `__call__(s, w) -> float`. A new instance is created for each run.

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

| Case | Behavior |
|---|---|
| No reference provided | Times, A/B ratio, statuses, and export are available; comparison fields are null in JSON and empty cells in CSV |
| Reference provided | `AnalyticalReference(event_time=..., trajectory=...)` from `gardenia.references`; each callback is optional, and the object is passed as `reference=` of the scenario |
| Invalid reference | The callback exception propagates; a non-finite/non-positive time or an invalid trajectory array raises `ValueError`; this is not a missing reference |
| Standard synthetic YAML | The `Scenario.build_reference()` adapter provides the previous analytics automatically |

The `event_time(w0, w_stop)` callback returns a positive time or `None` if there is no event.
The `trajectory(s_array, w0)` callback returns a finite array of widths of the same shape, in meters.
`ScalarModel` and RK45 do not depend on these callbacks. Detection of analytical methods on a user model is not performed.

In the saved configuration of a programmatic scenario, the model name, parameters, and `source: python_api` are recorded.
This is a description of the run: reproducing it requires the same Python factory code and explicit creation of the configuration.
YAML does not load factories or callbacks, and `load_config` rejects such entries; the YAML registry remains synthetic.
The physical MRE configuration still belongs to Stage 1B.

### Review Checks

| TZ Tests | File |
|---|---|
| T01–T07, T09–T13; custom model and integrator step failure | `tests/test_solvers.py` |
| YAML validation and compatibility with the original config | `tests/test_config.py` |
| T08, T13–T15; export, CLI, result protection, and convergence series | `tests/test_experiments.py` |
| CR01-T01–T03; model without analytics, partial references and their errors | `tests/test_optional_references.py` |

`CR01-T04` is verified by repeating the existing synthetic tests; tolerances `T01–T15` are preserved.

### Primary Acceptance Materials (CR-002)

The workflow `.github/workflows/tests.yml` installs pinned dependencies on Python 3.12, checks checkout cleanliness, and tests the specific SHA of the PR branch (not a temporary merge commit).
It then performs two baseline runs and two convergence series, validates the files with the script `scripts/acceptance_1a.py`, and publishes the artifact `acceptance-1a-<SHA>` with a 90-day retention period.

In GitHub Actions, select a successful run for the desired SHA, then `Artifacts → acceptance-1a-<SHA>`. The archive contains 18 primary files, `pytest.log`, and `acceptance_report.md` with a summary, SHA, environment, commands, and a CI link.
Downloading the artifact may require signing in to GitHub. Before the retention period expires, save the archive for long-term acceptance.

Local reproduction: use a separate clean checkout of the pinned commit and a new Python 3.12 environment, install dependencies according to the "Installation" section. In Bash/Zsh, run:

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

New directories are mandatory. The validator requires `git_dirty: false`, matching SHA and versions, CSV/JSON consistency, 26 rows per series, and compliance with the tolerances from CR-002.
Results remain outside Git; formal closure of 1A is a reviewer's decision based on the materials, not an automatic test status.

## Stage 1B — Magnetic Island (MRE)

The implementation follows TZ v1.2, §§11–13.
The working model is implemented independently: production code does not import the control `cycle1_mre.py`.
A (fixed ECCD profile) and B (profile depends on the current full width W) are compared.

```mermaid
flowchart LR
    YAML["mre_pair.yaml"] --> Model["MRE: geometry, profiles, three contributions"]
    Model --> Adapter["Numerical continuation F(Wstop)"]
    Adapter --> RK["Shared RK45 from 1A"]
    Model --> Quad["Quadrature 1/−F with partitioning"]
    RK --> Compare["Times, 10 pairs, alternatives, convergence"]
    Quad --> Compare
    Data["Table 2: immutable source data"] --> Compare
    Compare --> Export["CSV, JSON, YAML, PNG, report"]
```

| Component | Purpose |
|---|---|
| `physics/mre.py` | Physical RHS, diagnostics, explicitly separate numerical continuation, quadrature |
| `mre_config.py` | Strict configuration of the instantaneous centered experiment 1B |
| `mre_experiment.py` | Main series, three alternatives, convergence, free branch, and report |
| `data/table2.csv` | Copy of the original table from the v1.2 bundle; SHA-256 is saved in metadata |
| `tests/test_mre.py` | M01–M07, comparison with control results, export, and invalid inputs |

After installation according to the Installation section:

```bash
python -m gardenia.cli run --config configs/mre_pair.yaml --out results/mre_control
python -m gardenia.cli mre-study --config configs/mre_pair.yaml --out results/acceptance_1b
python -m pytest -q
```

`run` saves a pair with diagnostic columns: j₀, d, I_CD, η_CD, overlap, three contributions D (m⁻¹), and dW/ds. In the metadata — conventions, model/data version, SHA of the original table, settings, nfev, and the number of trial calls of the continuation.
In all results, `s` is dimensionless, `W` is in meters; τᵣ and times in seconds are `null`.

| `mre-study` Result | Content |
|---|---|
| `control/` | Control W₀=0.1247 m, threshold 0.001 m |
| `pairs/` | Trajectories, plots, configurations, and diagnostics of all 40 pairs |
| `table2_comparison.csv` | 10 main pairs at zero offset and instantaneous activation |
| `alternatives.csv` | Base + three alternatives ε/Lq/Lp/C_I, 40 pairs together with the base |
| `convergence.csv` | 17 configurations × 2 scenarios: separate rtol, atol, max_step, Wstop, and joint_fine |
| `free_rhs.csv`, `free_trajectory.csv` | Free branch without ECCD; separate scientific diagnostics |
| `ratios.png`, `summary.json`, `report.md` | Comparison with the publication, numerical criteria, limitations, and provenance |

For the quadrature, F<0 is checked on 2049 nodes of each continuous interval and at integration nodes.
This is a numerical diagnostic of possible equilibria; if the branch is non-decreasing, the reference is explicitly unavailable.
The integral is partitioned at W=2d(W), the η discontinuity is not smoothed. Trial W below the threshold receive F(Wstop) only in the adapter; the physical RHS is not called at W≤0. The trajectory state is not clipped.

Numerical acceptance checks that the error of each RK45/quad time is ≤1e−5 for the main series and base/joint_fine.
M06 additionally compares ratios with a separate control calculation within a tolerance of 2e−5.
The sensitivity of the ratio to thresholds 0.002–0.0001 m is marked with a separate flag if it exceeds 0.5%.
Agreement with the publication and falling within 5% are not used to fit coefficients and are not a criterion for software success.
In case of numerical failure or non-fulfillment of numerical criteria, `mre-study` returns a non-zero code; gaps are saved as null/empty cells, not replaced by horizon or zero.

Working model quadrature benchmark: s_A≈0.0111885566691, s_B≈0.00697954564173, R≈1.60304943093.
The published ratio 11.432/7.067≈1.61765954436 is a separate comparison metric.
Parameters local/unit_m/C_I=1 remain working conventions. Agreement on the original series used for choosing conventions is not an independent validation of real plasma.

CI runs tests 1A/1B and publishes `acceptance-1b-<SHA>` with results and pytest log (90 days).
The 1B configuration intentionally does not include second-scale calibration and delay: the full series of 60 pairs, exact activation docking, and M08–M12 belong to the next stage 1C. RL is not included in cycle 1.
