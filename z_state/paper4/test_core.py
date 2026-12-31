"""Run with .venv/bin/python -m pytest -q z_state/paper4."""
import csv
from math import pi
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import quad

from core import Measure, admissible_tilts, matched_peak, reversal_bound, worst_pair_excess
from core import two_query_code


@pytest.mark.parametrize("mu", [Measure(), Measure(-1), Measure(1), Measure(mode=1),
                               Measure(.2,.4,((0.,.2),(.39,.1),(1.,.1)))])
def test_stieltjes(mu):
    x = np.array([0., .15, .39, .7, .9, 1.])
    y = np.array([1., .97, .8, .38, .24, .1])
    def density(t):
        return mu.linear*(1+mu.tilt*(1-2*t))+mu.mode*pi/2*np.cos(pi*t/2)
    exact = quad(lambda t: np.interp(t,x,y)*density(t),0,1,points=x[1:-1])[0]
    exact += sum(m*np.interp(t,x,y) for t,m in mu.atoms)
    assert mu.code(x,y) == pytest.approx(exact, abs=2e-14)
    assert mu.code(x,np.ones_like(x)) == pytest.approx(1.)
    assert mu.code(x,1-x) == pytest.approx(mu.plateau(0))


def test_closed_forms():
    for a in (0,.5,.58,.95,.99999):
        for tilt in (-1,0,.5,1):
            expected = (1+a)/2 + tilt*(1-a)*(1+2*a)/6
            assert Measure(tilt).plateau(a) == pytest.approx(expected)
        assert Measure(mode=1).plateau(a) == pytest.approx(np.sinc((1-a)/2))
        assert matched_peak(Measure(),a) == pytest.approx(.009/(1+a))


def test_atoms_and_domain():
    m = Measure(atoms=((0.,.3),(.25,.2),(1.,.5)))
    assert m.code([0.,.5,1.],[1.,.5,0.]) == pytest.approx(.45)
    with pytest.raises(ValueError):
        Measure(atoms=((.1,1.1),))
    with pytest.raises(ValueError):
        Measure(1.01)
    with pytest.raises(ValueError):
        Measure().code([0.,0.,1.],[0.,1.,0.])
    with pytest.raises(ValueError):
        matched_peak(Measure(atoms=((1.,1.),)),.5)


def test_order_and_noise():
    assert reversal_bound([1,1],[1.2,1.1]) == 0
    assert reversal_bound([1,1.2],[1.1,1]) == pytest.approx(.1)
    assert admissible_tilts([]) == (-1,1,True,True)
    assert admissible_tilts(iter([(1,1)])) == (-1,1,False,True)
    assert admissible_tilts([(.5,1),(.5,-1)],.125) == (-.25,.25,False,False)
    assert admissible_tilts([(.5,1),(.5,-1)],.25) is None
    assert admissible_tilts([(0,0)]) is None
    with pytest.raises(ValueError):
        worst_pair_excess([0],[1])


def test_two_query_benchmark():
    # Two ordered features in [0,1]^2, L_i=exp(-a*x_i).
    # Each ratio <= exp(a). Opposite corners attain that upper bound.
    a = .2
    x = np.linspace(0.,1.,21)
    levels = np.exp(-a*np.column_stack((x,1-x)))
    np.testing.assert_allclose(two_query_code(levels),np.exp(-a/2))
    assert reversal_bound(levels[0],levels[-1]) == pytest.approx(np.expm1(a))
    assert max(levels[:,0])/min(levels[:,0])-1 == pytest.approx(np.expm1(a))
    with pytest.raises(ValueError):
        two_query_code([0.,1.])


def test_regression():
    with Path(__file__).with_name("pairs.csv").open() as file:
        table = list(csv.DictReader(file))
    assert len(table)==3*10*7
    for n in (100,200,400):
        for a, bound in [(.58,.015),(.95,.028)]:
            group = [r for r in table if r["name"]=="reversal"
                     and int(r["n"])==n and float(r["a"])==a]
            assert len(group)==7
            assert (float(group[0]["slope_per_m"]) <= 1.8) == (a==.58)
            x,y = [np.array([float(r[k]) for r in group]) for k in ("left_us","right_us")]
            assert y[0] < x[0] and y[3] > x[3]
            assert 100*reversal_bound(x,y)>bound
            np.testing.assert_allclose(100*worst_pair_excess(x,y),
                                       [float(r["excess_pct"]) for r in group])
