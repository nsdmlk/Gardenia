Gardenia 12. Python 3 with mpmath, assertions enabled. From this folder run

    sh verify.sh > repeat.txt
    diff results.txt repeat.txt

previous.py and constants.py preserve free dynamics, fixed beam and scalar checks from previous notes. They print some prior bounds. geo.py encloses the signed background curvatures. thermal.py imports constants.py and checks mode and self-heating bounds; the auxiliary upper() uses the enclosing cell's bh. bound.py combines the outward rounded estimates and verifies the continuous schedule exclusions. Read the five-page report for assumptions and proof. The interval computations support the analytical argument; no PDE solver, experimental data, formal theorem prover or stochastic noise law is used. Unit conventions: seconds and metres in heat transport, milliseconds and millimetres for drift, percentage points for absolute measurement errors.
Optional PDF rendering: python3 render.py (reportlab with system DejaVu fonts). report.txt is UTF-8. License retained for prior Gardenia code.
