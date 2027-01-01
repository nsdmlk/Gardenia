Gardenia 09 — internal model test
Run Python 3 with mpmath and assertions enabled in this directory.

    python3 previous.py
    python3 bounds.py > repeat.txt
    diff results.txt repeat.txt

previous.py retains free-root checks and earlier fixed-d tests. bounds.py checks new inequalities, not PDE existence or proof logic. Input numbers are model choices. K is extended by replacing d in the small-W formula at fixed q. No raw diagnostic data. Optional report rendering: python3 render.py with reportlab and system DejaVu fonts. report.txt is UTF-8. The prior Gardenia license is retained.
