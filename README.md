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

## Current Status

* **Completed:** Problem formulation, Dual-Anchor Conformal Shrinkage architecture, and evaluation protocol design.
* **Next:** Integrating baseline controllers in Gym-TORAX, calibrating conformal intervals on offline discharge data, and running chattering vs. phase-lag ablations.
