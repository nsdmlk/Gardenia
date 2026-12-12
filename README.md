<p align="center">
  <img src="docs/assets/gardenia-header.svg" alt="Gardenia — Physics × Machine Learning. BMSTU × BIT." width="100%" />
</p>

<p align="center">
  <a href="#research">Research</a> ·
  <a href="#current-status">Current status</a> ·
  <a href="#quick-start">Quick start</a> ·
  <a href="#documentation">Documentation</a>
</p>

<p align="center">
  <a href="https://bmstu.ru/"><img src="docs/assets/bmstu-card.svg" alt="Bauman Moscow State Technical University" width="360" /></a>
  &nbsp;
  <a href="https://english.bit.edu.cn/"><img src="docs/assets/bit-card.svg" alt="Beijing Institute of Technology" width="360" /></a>
</p>

**Gardenia explores how physical models and uncertainty estimates can guide learning-based plasma control.** We begin with reproducible magnetic-island dynamics, establish numerical and physical checks, and then investigate reinforcement learning on that foundation.

The current implementation is a deterministic simulation and verification toolkit. RL methods are the next research direction.

## Research

A controller should respond quickly when plasma conditions change, while avoiding unnecessary oscillations in its commands. Gardenia investigates whether a trusted physical controller and uncertainty-aware regularization can help balance those objectives.

| Physical foundation | Learning direction | Shared question |
|---|---|---|
| Magnetic-island dynamics, ECCD and model uncertainty | Offline RL and the proposed Dual-Anchor Conformal Shrinkage method | When can a learned controller remain effective as its physical model becomes uncertain? |

Our proposed method combines a **physical reference action** with **adaptive temporal regularization**. Its benefit remains a hypothesis to test against baselines, ablations and conditions outside the tuning set.

## Current status

| Stage | Scope | Status |
|---|---|---|
| **1A · Numerical core** | Scalar ODE integration, events, optional references and reproducible exports | Accepted by the physicist |
| **1B · Magnetic island** | Independent working MRE, 10 primary A/B pairs, alternative conventions and convergence | Reviewed by the physicist; continuation approved |
| **1C / 1В · Extended diagnostics** | 60 pairs, offsets, delayed ECCD and time-scale interpretation | Implemented; results awaiting physics review |
| **2A · Stepped environment** | Replaceable physics, reset/step, exact observations and legacy regression | Implemented; review pending |
| **Learning-based control** | Physical baselines, RL experiments and uncertainty-aware control | Future research |

The Stage 1B reference configuration reproduces the **published A/B time ratios** with **0.925% RMS error** across ten pairs. Numerical agreement is checked separately against quadrature. These are comparisons within a working reduced model and do not establish validation against real plasma measurements.

[Review Stage 1B findings →](docs/GDN-C01-1B-REPORT.md) · [Review the physical specification →](docs/TZ_v1.2/Gardenia_C01_v1.2/Gardenia_Cycle_01_Independent_Developer_TZ_v1.2.md)

## Quick start

Requires **Python 3.12**. Computations run locally on CPU; dependencies are pinned.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-lock.txt
python -m pip install --no-deps --no-build-isolation -e .

# Run the magnetic-island control pair.
python -m gardenia.cli run --config configs/mre_pair.yaml --out results/mre_control

# Run the complete Stage 1B study.
python -m gardenia.cli mre-study --config configs/mre_pair.yaml --out results/mre_study

# Run Stage 1C: 60 pairs with offsets and delayed ECCD.
python -m gardenia.cli mre-extended --config configs/mre_pair.yaml --out results/mre_extended
```

On Windows, activate with `.venv\Scripts\activate`. Each run needs a new output directory. Results include trajectories, parameters, diagnostics, metrics and plots; the full study adds comparisons, convergence tables and a report.

Run all checks with `python -m pytest -q`.

```bash
# Stage 2A: stepped environment and clean-checkout acceptance.
python -m gardenia.cli env-run --config configs/c02_2a_legacy.yaml --out results/2a_legacy
python scripts/acceptance_2a.py --out results/acceptance_2a
```

The Stage 2A example uses tighter solver tolerances to verify widths near the stopping threshold. See the [numerical findings](docs/GDN-C02-2A-RESULTS.md).

## Documentation

| Start here | What you will find |
|---|---|
| [Developer guide](docs/DEVELOPMENT.md) | Architecture, custom models, commands, exports and acceptance workflows |
| [Cycle 1 specification](docs/TZ_v1.2/Gardenia_C01_v1.2/Gardenia_Cycle_01_Independent_Developer_TZ_v1.2.md) | Equations, conventions, experiments and numerical criteria |
| [Physics review brief](docs/GDN-C01-PHYS-REQ-001.md) | Open physical questions and responsibilities |
| [Source data and provenance](docs/TZ_v1.2/Gardenia_C01_v1.2/data/README.md) | Published Table 2, units and interpretation |
| [Stage 1A results](docs/GDN-C01-SYNTH-001_RESULTS.md) | Initial synthetic experiments and links to acceptance instructions |
| [Stage 1B physics review](docs/GDN-C01-1B-REPORT.md) | Accepted working conventions, physical limitations and permission to continue |
| [Stage 1C results](docs/GDN-C01-1C-RESULTS.md) | Extended diagnostics, calibrated times and the delayed-ECCD discrepancy |
| [CI & experiment artifacts](https://github.com/nsdmlk/Gardenia/actions/workflows/tests.yml) | Test runs and downloadable acceptance bundles for each revision |

<details>
<summary><strong>Repository at a glance</strong></summary>

```text
configs/                 Experiment configurations
src/gardenia/physics/    Synthetic problems and the working MRE
src/gardenia/            Solver, experiment pipelines, metrics and plots
tests/                   Numerical and integration checks
docs/                    Specifications and developer documentation
ideas/                   Research proposals and source material
results/                 Generated outputs (excluded from Git)
```

</details>

---

[MIT license](LICENSE) · [Visual assets & university logo sources](docs/assets/SOURCES.md)
