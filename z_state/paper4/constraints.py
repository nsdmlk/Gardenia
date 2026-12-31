"""Necessary tilt bounds and finite witness statistics from pairs.csv."""
from collections import defaultdict
import csv
from itertools import combinations
from pathlib import Path
from core import Measure, admissible_tilts, reversal_bound

HERE = Path(__file__).resolve().parent


def observations(n, restricted):
    data = defaultdict(dict)
    with (HERE/"pairs.csv").open() as file:
        for row in csv.DictReader(file):
            if int(row["n"]) != n or (restricted and row["group"] != "gradient"):
                continue
            samples = data[float(row["delay_tau"])]
            samples[(0.,.009)] = float(row["left_us"])
            samples[(float(row["a"]),float(row["peak"]))] = float(row["right_us"])
    return data


def moment(pair):
    a, b = pair
    return b*Measure().plateau(a), b*(1-a)*(1+2*a)/6


def necessary(data, excess):
    margins = []
    for sample in data.values():
        for x,y in combinations(sample,2):
            if sample[x] > sample[y]:
                x,y = y,x
            if sample[y] > (1+excess)*sample[x]:
                c,s = moment(x)
                d,t = moment(y)
                margins.append((c-d,s-t))
    return margins


def main():
    for n in (100,200,400):
        for limited in (True, False):
            data = observations(n,limited)
            assert len(data)==7 and all(len(g)==(6 if limited else 11) for g in data.values())
            for delays in [(0.,.375),tuple(data)]:
                best = max((100*reversal_bound([data[d][x] for d in delays],
                                               [data[d][y] for d in delays]),x,y)
                           for x,y in combinations(data[0.],2))
                print(n,"gradient" if limited else "wide",len(delays),"delays, max reversal (%)",best)
            for pct in (.1,.05,.03,.02,.01):
                margins = necessary(data,pct/100)
                interval = admissible_tilts(margins)
                print(n,"gradient" if limited else "wide",pct,len(margins),interval)


if __name__=="__main__":
    main()
