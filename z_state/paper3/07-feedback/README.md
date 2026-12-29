# Gardenia • Paper 3 • Note 07
Read report.txt (UTF-8, ~ separates pages). Local reproduction with Python 3, mpmath and g++ on Linux, assertions enabled.
    
    python3 previous.py
    python3 certificate.py > test.txt
    diff check.txt test.txt
    g++ -O3 train.cpp -o train
    python3 train.py

previous.py checks the antecedent free roots and other bounds from note 06. certificate.py checks scalar inequalities and midpoint quadrature enclosures for note 07. The comparison arguments are analytical, not machine-verified. train.py overwrites train.csv and train96.csv in the current directory (48 cells/2 us and 96 cells/1 us). Compare stdout with train.txt; last digits may depend on the compiler. These scans are numerical only. They estimate the two edges at the end of a 2 ms current decay period under opposite power errors. The moving coordinate drift is included. Exploratory control test only, no device calibration. Optional PDF rendering uses render.py with reportlab and DejaVu fonts. License file retained for Gardenia material.
