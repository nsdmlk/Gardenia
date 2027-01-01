Historical instructions for DRAFT02 only. DRAFT05 already includes the updated fragments in Section 10.

# Proposed changes against the 15-page DRAFT02

1. Place DRAFT02_insert.tex beside main.tex. In end.tex immediately before \sub{Conclusion} add \input{DRAFT02_insert}.
2. In the conclusion replace "No single example here establishes both robust suppression and reliable early detection." with "The joint example requires a hypothetical local absorption measurement. Practical joint performance remains open."
3. Retain the abstract's caveat about the original threshold pair. If adding one sentence there use "For a separate moving-layer pair a local comparison bound excludes a robust two-micrometre window under one percent common power uncertainty within our specified open-loop class." Do not replace the 0.8 nm statement for Theorem 3.
4. Retain the distinction between the earlier illustrative experiments and the additional matched-pair test. The latter has a different peak and mean, is prepared with a frozen layer, then evolves in physical coordinates with a moving edge. No sensor output changes the command.
5. Add this archive as supplement S20 and link its full mathematical proof (pp. 2–6) alongside the proposed text. Translate the supplement for an English submission. In Appendix B change "S01--S19" to "S01--S20" only when S20 is attached. Do not imply that a real instrument satisfies the conditional absorption threshold. Cite Spakman and Han as in DRAFT02, plus Wagner and Brookman if adding instrumentation detail.
6. New evidence rows: all-program exclusion → certificate.py upper and final.py broad; single-pair rectangles → final.py and report pp. 5–6; temperature information → final.py ece; counterexamples → witness.csv and witnesses.py. See sources.txt.

Steps 1 and 2 were test-compiled locally with pdfLaTeX without shell escape on a scratch copy. No original source files were changed. This is a proposed insertion, not an approved new paper version.
