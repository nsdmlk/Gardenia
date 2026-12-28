"""Local I/O and shared definitions. Input from TEXTOR-003 via TEXTOR-008."""

from pathlib import Path
import sys
import csv
import numpy as np

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "TEXTOR-008"))
from data008 import Trace, FILES, T_ON, T_OFF, BEAM  # noqa: E402,F401
from model import advance, observe, basis, phi  # noqa: E402,F401
from coupled import steady  # noqa: E402,F401


def save(name, items):
    data = list(items)
    with (ROOT / name).open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=data[0].keys(), lineterminator="\n")
        w.writeheader()
        w.writerows(data)


def read(name):
    with (ROOT / name).open(encoding="utf-8") as f:
        return list(csv.DictReader(f))


def data(tr):
    return 100 * (np.r_[tr("on", T_ON), tr("off", T_OFF)] - tr.bg["pre"])
