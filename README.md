<p align="center">
  <img src="docs/assets/gardenia-header.svg" alt="Gardenia research programme — How much can a single measurement tell us about a plasma?" width="100%" />
</p>

<p align="center">
  <a href="#research">Research</a> ·
  <a href="#one-example">One example</a> ·
  <a href="#what-we-found">What we found</a> ·
  <a href="#reproduce-the-results">Reproduce the results</a> ·
  <a href="#people">People</a>
</p>

**Gardenia is a research programme in plasma physics, mathematics and machine learning.** We study how much information we need to predict and control changes in a fusion plasma.

Our first study looks at **magnetic islands**. A tokamak uses magnetic fields to confine hot plasma. Sometimes the field lines form island-shaped patterns that let heat escape more easily. Researchers can use microwaves to drive an electric current that helps an island shrink. This technique is called *electron cyclotron current drive* (ECCD).

**If we know the island's width when the microwaves switch on, can we predict how long it will take to shrink?**

## Research

| Area | Question | Where the work stands |
|---|---|---|
| Plasma physics | Can two islands of the same width evolve differently because of their past? | We are testing whether the distribution of electric current inside an island can retain a memory of its past. |
| Mathematics | Can different observations agree on a single ranking? | We developed a test for agreement and a way to calculate the smallest changes needed to restore it. |
| Machine learning | What does a controller need to observe to decide when to act? | We built a step-by-step simulator. We plan to compare reinforcement learning with controllers based on physics. |

## One example

In [Table 2 of their paper](https://arxiv.org/pdf/1309.4571v1#page=14), Chatziantonaki and colleagues report how long simulated magnetic islands took to shrink. They modelled the driven current in two ways. Profile A stays fixed. Profile B changes with the island's width.

Here are two runs with the current aimed at the island centre. The times are measured from the moment ECCD starts. **The shorter time in each column is in bold.**

| Initial island width | ECCD starts | Time with profile A | Time with profile B |
|---|---|---:|---:|
| 165.4 mm | After 2 seconds | **21.620 s** | 13.518 s |
| 174.9 mm | Immediately | 21.739 s | **12.467 s** |

**The delayed run is faster with A and slower with B.** Why is that surprising?

The island can change width during the wait. We do not need to know by how much. Suppose A and B use the same width at switch-on for each run. Suppose each profile follows the same rule with or without a delay, and a wider island can never reach the target sooner. Then A and B can predict different times or give a tie, but they cannot rank the runs in opposite orders.

## What we found

- **How close was our simulation?** With immediate, centred ECCD, we divided the time for A by the time for B at ten starting widths. Our ratios differed from the published ones by **0.925%** in root-mean-square relative terms. We used those same ratios to choose the model settings.
- **Could the clock explain the disagreement?** We checked all **120 published simulation times** across ten starting widths, two start times, two profiles and three aiming positions. We tried subtracting a common offset from the delayed times. No offset from zero to two seconds makes all six combinations of profile and position agree on the order.
- **How large is the gap?** Even with the best clock offset, at least one individual time must change by **51.75 milliseconds** or more. If we allow ties, we can reach that limit by subtracting **947.5 milliseconds** from every delayed time and adjusting six entries individually.

The cause of the disagreement remains open. The table alone cannot tell us whether the island retains a memory of its past. Testing predictions against measurements from a real plasma is a separate step.

<details>
<summary><strong>How the physics question led to a mathematical problem</strong></summary>

Imagine trying to sort the rows of a table so that every column increases or stays level as you read down. Each column represents a different way of observing the same underlying quantity. For our island problem, that quantity is the width when ECCD begins.

If each value has its own uncertainty range, two rows may fit together when considered alone. Can we choose one value for every entry so that **all rows fit at once**? Our mathematical work studies how much more adjustment the whole table can require than its most difficult pair of rows.

[Working manuscript in English (LaTeX)](theorem/paper2/main.tex) · [Proofs and algorithms (Russian)](theorem/README.md) · [Application to the island data (Russian)](theorem/CYCLE1_DIRECTION.md)

</details>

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
| Memory in the island profile | [Hypothesis and limitations (Russian)](ideas/island_z/README.md) · [Numerical experiments](ideas/island_z/probe.py) |
| Control | [Simulation environment](src/gardenia/environment/) · [Numerical checks (Russian)](docs/GDN-C02-2A-RESULTS.md) · [Proposed learning method (PDF)](ideas/Conformal_Dual_Regulation.pdf) |

</details>

## People

<table align="center">
  <tr>
    <td align="center"><strong>Maxim Kovalev</strong><br />
      <a href="https://bmstu.ru/"><img src="docs/assets/bmstu-card.svg" alt="Bauman Moscow State Technical University" width="350" /></a><br />
      Moscow, Russia
    </td>
    <td align="center"><strong>Ilya Emelyanov</strong><br />
      <a href="https://english.bit.edu.cn/"><img src="docs/assets/bit-card.svg" alt="Beijing Institute of Technology" width="350" /></a><br />
      Beijing, China
    </td>
  </tr>
</table>

[MIT licence](LICENSE) · [Artwork and university logo sources](docs/assets/SOURCES.md)
