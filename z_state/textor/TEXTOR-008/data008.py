"""Shared inputs. Time arguments are ms, lengths m, D in m²/s, contrasts are fractions."""

from pathlib import Path
import csv
import numpy as np

HERE = Path(__file__).resolve().parent
SRC = HERE.parent / "TEXTOR-003"
FILES = {
    "EPS": ("before", "peak", "width_on", "width"),
    "thesis": tuple(f"fig93_{j}" for j in range(4)),
}
D0 = 0.1247**2 / (np.pi**2 * 0.001)
BEAM = 0.01904
Q0 = 4.365363490834535
T_ON = np.arange(0.0, 21.0, 2.0)
T_OFF = np.arange(0.0, 11.0, 2.0)


def write(name, rows):
    rows = list(rows)
    with (HERE / name).open("w", newline="", encoding="utf8") as f:
        w = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def rows(name):
    with (HERE / name).open(encoding="utf8") as f:
        return list(csv.DictReader(f))


class Trace:
    def __init__(self, name):
        self.name = name
        self.traces = {}
        for key, file in zip(("on", "off", "won", "woff"), FILES[name]):
            t, v = np.loadtxt(SRC / (file + ".csv"), delimiter=",", skiprows=1).T[:2]
            assert np.all(np.diff(t) > 0) and np.all(v > 0)
            self.traces[key] = (t, v)
        self.bg = dict(
            pre=np.median(self("on", np.arange(-46, -3, 2))),
            late=np.median(self("off", np.arange(10, 75, 2))),
            zero=0.0,
        )
        self.top = dict(
            at0=self("off", 0.0),
            preceding=np.median(self("off", np.arange(-10, -1, 2))),
        )

    def __call__(self, key, times):
        t, v = self.traces[key]
        if np.min(times) < t[0] or np.max(times) > t[-1]:
            raise ValueError("Requested point outside the digitization")
        return np.interp(times, t, v)

    def segment(self, key, start, end):
        t = self.traces[key][0]
        cuts = np.r_[start, t[(t > start) & (t < end)], end]
        return cuts, self(key, cuts)

    def clock(self, key, start, end):
        t, w = self.segment(key, start, end)
        return np.pi**2 * 0.001 * np.sum(np.diff(t) / (w[:-1] * w[1:]))
