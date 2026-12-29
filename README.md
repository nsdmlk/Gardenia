<p align="center">
  <img src="docs/assets/gardenia-header.svg" alt="Gardenia research programme — How much can a single measurement tell us about a plasma?" width="100%" />
</p>

<p align="center">
  <a href="#manuscripts">Manuscripts</a> ·
  <a href="#the-physics-question">Physics</a> ·
  <a href="#from-pairs-to-a-common-order">Mathematics</a> ·
  <a href="#what-should-we-measure">Current research</a> ·
  <a href="#reproduce-the-results">Reproduce the results</a>
</p>

<p align="center">
  <a href="https://bmstu.ru/"><img src="docs/assets/bmstu-card.svg" alt="Bauman Moscow State Technical University" width="360" /></a>
  &nbsp;
  <a href="https://english.bit.edu.cn/"><img src="docs/assets/bit-card.svg" alt="Beijing Institute of Technology" width="360" /></a>
</p>

<p align="center">
  <strong>Maxim Kovalev</strong> (BMSTU, Moscow, Russia)
  &nbsp;·&nbsp;
  <strong>Ilya Emelyanov</strong> (BIT, Beijing, China)
</p>

**Gardenia is a student-led research programme in plasma physics, discrete mathematics and machine learning.** We study what a controller would need to measure to predict how a magnetic island will respond to microwave power.

In a tokamak, magnetic field lines can form island-shaped structures that let heat escape more easily. Microwaves can drive a local electric current that helps an island shrink. This technique is called *electron cyclotron current drive* (ECCD).

**If two islands have the same width when ECCD starts, what else do we need to know to predict how quickly they will shrink?**

## Manuscripts

| Study | Authors | Status and supporting material |
|---|---|---|
| *An order-based consistency test for delayed ECCD stabilization times in scalar magnetic-island models* | Maxim Kovalev, Ilya Emelyanov | Manuscript in preparation · [Results and assumptions](docs/GDN-C01-THEOREMS.md) · [Data](src/gardenia/data/table2.csv) |
| *From Pairwise Corrections to a Common Row Order under Heterogeneous Tolerances* | Ilya Emelyanov, Maxim Kovalev | Preparing for arXiv (`math.CO`) · [Proofs and calculations](theorem/paper2/) · [Verification code](theorem/paper2/delta-4-7-for-ilya/verification/) |

## The physics question

In [Table 2 of their paper](https://arxiv.org/pdf/1309.4571v1#page=14), Chatziantonaki and colleagues report how long simulated magnetic islands took to shrink. They modelled the driven current in two ways. Profile A stays fixed. Profile B changes with the island's width.

Here are two runs with the current aimed at the island centre. For this comparison we interpret the reported times as starting when ECCD switches on. **The shorter time in each column is in bold.**

| Initial island width | ECCD starts | Time with profile A | Time with profile B |
|---|---|---:|---:|
| 165.4 mm | After 2 seconds | **21.620 s** | 13.518 s |
| 174.9 mm | Immediately | 21.739 s | **12.467 s** |

**The delayed run is faster with A and slower with B.** Why is that surprising?

The island can change width during the wait. We do not need to know by how much. Suppose A and B use the same width at switch-on for each run. Suppose each profile follows the same rule with or without a delay, and a wider island can never reach the target sooner. Then A and B can predict different times or give a tie, but they cannot rank the runs in opposite orders.

### What the full table tells us

- **How close was our simulation?** With immediate, centred ECCD, we divided the time for A by the time for B at ten starting widths. Our ratios differed from the published ones by **0.925%** in root-mean-square relative terms. We used those same ratios to choose the model settings.
- **Could the clock explain the disagreement?** We checked all **120 published simulation times** across ten starting widths, two start times, two profiles and three aiming positions. We tried subtracting a common offset from the delayed times. No offset from zero to two seconds makes all six combinations of profile and position agree on the order.
- **How large is the gap?** Even with the best clock offset, at least one individual time must change by **51.75 milliseconds** or more. If we allow ties, we can reach that limit by subtracting **947.5 milliseconds** from every delayed time and adjusting six entries individually.

The **51.75 ms** bound measures the cost of restoring a common order. The cause of the disagreement remains open. The table alone cannot establish whether a magnetic island retains a memory of its past.

## From pairs to a common order

Suppose several instruments record the same events. Each reading has a tolerance. How much must we enlarge those tolerances so that every instrument can rank the events in the same order?

Even three events can expose the problem. One pair favours **A before B**, another **B before C**, and the third **C before A**. Each comparison works on its own. Together they form a cycle.

Our second manuscript asks how much the hardest pair can underestimate the correction needed for the whole table. We also ask how small a part of the table can certify that correction.

**For four columns, the worst-case row count doubles from four to eight.** Suppose some rows must stay in a prescribed order that every original column respects. Four rows suffice when each tolerance is a row factor times a column factor. Allowing even an arbitrarily small departure from this pattern can make eight rows necessary. Yet if each tolerance increases by at most 1% from its factored value, four rows still certify more than 99% of any positive correction.

[Mathematical framework](theorem/README.md) · [Near-separable tolerances](theorem/paper2/near_separable.tex) · [Exact coefficients for four to seven blocks](theorem/paper2/delta-4-7-for-ilya/)

## What should we measure?

We are testing whether the present width, its rate of change and a few measurements of temperature and current can replace a detailed history of the island. We call this proposed description the [Gardenia state (G-State)](z_state/G_STATE_RU.md).

| Evidence | What we learnt |
|---|---|
| [ECCD simulations](z_state/PI_RESPONSE_RU.md) | Two runs had the same initial width, microwave power and initial ratio of heating to heat loss. With different temperature profiles and beam positions, the extra shrinkage due to ECCD after 1 ms was **5.00 µm** in one run and **3.90 µm** in the other. |
| [Published TEXTOR heating curves](z_state/textor/TEXTOR-009/README_RU.md) | Adding a memory variable to a width-dependent model improved the fit to digitised curves. On points left out of the fit, the model with constant thermal diffusivity predicted the temperature contrast more accurately. |
| [Synthetic diagnostic tests](z_state/textor/TEXTOR-009/METHODS_RU.md) | A change in the shape of the temperature profile can look like a change in heat transport at the island centre. In one test, a second measurement away from the centre helped distinguish the two. |

The TEXTOR study concerns microwave **heating** (ECRH). We digitised published plots because the raw diagnostic signals were unavailable. How well those observations constrain heat transport remains an open question.

**Next experiment.** Can a second temperature measurement improve predictions across different profile shapes and measurement timings? The answer will help us choose what a controller can observe. We have a [step-by-step simulator](src/gardenia/environment/) and plan to compare reinforcement learning with physics-based control.

## Reproduce the results

The [original table](ideas/1309.4571v1.pdf#page=14) and its [CSV transcription](src/gardenia/data/table2.csv) are in this repository. Run these commands from the repository root with **Python 3.12**. The order checks use only the Python standard library.

```bash
# Find the best clock offset and show one set of changes.
python3.12 -m theorem.gardenia

# Check the result independently by trying all 184,756 ways to merge the two series.
python3.12 -m theorem.cycle1_repair
```

The first command should report `947.5` for the offset and `51.75` for the maximum change, both in milliseconds.

<details>
<summary><strong>Check the mathematical certificates</strong></summary>

Run the second-coefficient audit from the directory containing its data files. It uses the Python standard library and should print `PASS` for each size from 4 to 7.

```bash
cd theorem/paper2/delta-4-7-for-ilya/verification
python3.12 -I -S audit.py
```

For the leading coefficients, see the [independent verification instructions](theorem/paper2/review-for-ilya-2026-12-24/verification/README.md).

</details>

<details>
<summary><strong>Run the plasma simulations and tests</strong></summary>

The simulations use a reduced form of the modified Rutherford equation to track island width. They run locally on a CPU. Create a virtual environment and install the pinned dependencies.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-lock.txt
python -m pip install --no-deps --no-build-isolation -e .
```

On Windows, activate the environment with `.venv\Scripts\activate`. Choose a fresh output directory for each run.

```bash
# Compare the two current profiles for one starting width.
python -m gardenia.cli run --config configs/mre_pair.yaml --out results/mre_control

# Reproduce the ten time ratios and check numerical convergence.
python -m gardenia.cli mre-study --config configs/mre_pair.yaml --out results/mre_study

# Simulate all 60 pairs, including delayed and off-centre current drive.
python -m gardenia.cli mre-extended --config configs/mre_pair.yaml --out results/mre_extended

# Run the step-by-step simulation and the test suite.
python -m gardenia.cli env-run --config configs/c02_2a_legacy.yaml --out results/2a_legacy
python -m pytest -q
```

See the [developer guide](docs/DEVELOPMENT.md) for the model interfaces, output files and checks that require a clean checkout. [GitHub Actions](https://github.com/nsdmlk/Gardenia/actions/workflows/tests.yml) provides test logs and experiment outputs.

</details>

<details>
<summary><strong>Explore the research notes and code</strong></summary>

| Topic | Sources |
|---|---|
| Published data | [Source and units (Russian)](docs/TZ_v1.2/Gardenia_C01_v1.2/data/README.md) · [Table 2 (CSV)](src/gardenia/data/table2.csv) |
| Island dynamics | [Physical model](src/gardenia/physics/) · [Immediate activation (Russian)](docs/GDN-C01-1B-REPORT.md) · [Delayed activation (Russian)](docs/GDN-C01-1C-RESULTS.md) |
| Common order | [Proofs (Russian)](theorem/CLOCK_REPAIR.md) · [Algorithm](theorem/clock_repair.py) · [Independent check](theorem/cycle1_repair.py) |
| Temperature and current | [Research overview (Russian)](z_state/README.md) · [Matched simulations (CSV)](z_state/pi_matched_pair.csv) · [ECCD response code](z_state/pi_response.py) |
| TEXTOR | [Study index (Russian)](z_state/textor/README.md) · [Heat transport bounds](z_state/textor/TEXTOR-007/README_RU.md) · [Heating and cooling](z_state/textor/TEXTOR-008/README_RU.md) · [Model comparison (CSV)](z_state/textor/TEXTOR-009/summary.csv) |
| Memory in the island profile | [Hypothesis and limitations (Russian)](ideas/island_z/README.md) · [Numerical experiments](ideas/island_z/probe.py) |
| Control | [Simulation environment](src/gardenia/environment/) · [Numerical checks (Russian)](docs/GDN-C02-2A-RESULTS.md) · [Proposed learning method (PDF)](ideas/Conformal_Dual_Regulation.pdf) |

</details>

---

[MIT licence](LICENSE) · [Artwork and university logo sources](docs/assets/SOURCES.md)
