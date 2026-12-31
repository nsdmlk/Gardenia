"""Sufficient adversarial noise for overlap of two observation boxes."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "14-exact-radius"))
from check_reduction import A, F0, m, rc  # noqa: E402


def main():
    # Constant beam, identical controls and calibration for both preparations.
    amp = (3 * A(".1") * A(".087") * A(".03")).exp()
    assert amp < A("1.001")
    weight = (-A(25) / 900).exp() / (30 * m.ROOT)
    fixed = 295 * rc.HOT * rc.W_MAX * weight * amp / 4
    loop = A(".05") * A(".1") * A(".01") * 3 / (100 * F0)
    growth = (A(".00041") * A("48.01") + A(".004") * A(".00105")).exp()
    width = growth * loop * fixed / (1 - growth * loop * A("1.32"))
    observed = A(".95") * (fixed + A("1.32") * width)
    m.show("fixed-path signal upper (pp)", fixed)
    m.show("width discrepancy upper (mm)", width)
    m.show("measurement discrepancy upper (pp)", observed)
    m.show("sufficient noise per observation (pp)", observed / 2)
    assert observed < A(".191")
    print("PASS")


if __name__ == "__main__":
    main()
