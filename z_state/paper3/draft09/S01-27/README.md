# Gardenia | Paper 3 | DRAFT07 | Internal review

Open Gardenia_Paper3_DRAFT07.pdf. For Overleaf import only Gardenia_Paper3_DRAFT07_Overleaf.zip with root main.tex, compiler pdfLaTeX. The Russian report is Gardenia_Paper3_DRAFT07_Report_RU.pdf. No author approval, experimental validation, priority or publication is implied. The working title and pending declarations are unchanged.

CLAIM_EVIDENCE.md maps the 23 pages to the computations. AUDIT.md records the internal review and open questions. SOURCES.md notes the status of literature and data. S26 contains the standalone Russian calibration report, original proposal for an English insert and its inputs. The integrated write-up supersedes the insert. S27/design.md and S27/README.md explain sampling and checks. Supplementary inserts are historical and should not be appended again.

S01–19 reside in evidence/z_state/paper3. S20–27 and S23Audit reside at archive root. Earlier manuscripts and Git history are not required. Historical technical notes, version labels and reference outputs inside numbered studies remain as originally checked. The comparison certificates concern their respective mathematical hypotheses. No code in this package is a formal verification of all PDE proofs.

## Replay in a fresh writable extraction

Tested with Python 3.12, NumPy 2.3.5, SciPy 1.17.0, matplotlib 3.10.8, mpmath 1.3.0 and ReportLab on Linux. Use DejaVu fonts and TeX Live. No authentication or network required. Keep assertions enabled. Work from the extracted root. Verify checksums before any replay, as full commands regenerate outputs. Use a new extraction if repeating. Logs in qa/ were produced in this revision. Last digits and plot metadata may depend on software versions.

    sha256sum --quiet -c FILES.sha256
    sh quick.sh
    sh run_checks.sh 1
    sh run_checks.sh 2
    sh run_checks.sh 3
    sh run_checks.sh 4
    (cd S25 && OPENBLAS_NUM_THREADS=1 python -B ../confirm.py)
    sh cycle.sh

quick.sh checks stored data, hashes, certificate arithmetic and the new timing comparison. Group 1 replays S01–19 standard checks and builds the three paper figures at archive root. Group 2 regenerates S20–S22 and checks the width law, a second statistical implementation and event times. Group 3 reruns S23, S23Audit on reference data and S24. Group 4 regenerates S25. confirm.py replays the long ramp at +2 mm. cycle.sh regenerates the S26 and S27 tables, including two discretization families. No global search is needed. The commands run selected standard checks, not every exploratory parameter search. See the scripts for the precise lists.

    mkdir manuscript
    cd manuscript
    unzip ../Gardenia_Paper3_DRAFT07_Overleaf.zip
    for i in 1 2 3; do pdflatex -no-shell-escape -halt-on-error main.tex || exit 1; done
    cd ..
    python -B summary.py

The plots in the Overleaf project are the regenerated copies. summary.py typesets report.md and its numeric table. S26 has separate XeLaTeX instructions. Internal per-study checksums intentionally refer to the preserved original study files, not the new English paper. S27 uses the S25 implementation; S26 contains a frozen copy under data/. Verify legacy inputs against FILES.sha256 before replay.
