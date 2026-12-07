import math
from dataclasses import replace
from pathlib import Path
import sys

import pytest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from cycle1_mre import Physics, Settings, profile, efficiency, terms, rhs, solve, quadrature, breakpoint, read_table, load_config, audit


def test_geometry():
    p=Physics()
    assert p.rs == pytest.approx(.7756717519,rel=1e-9)
    assert p.Btheta == pytest.approx(.459564662,rel=1e-8)
    assert p.epsilon == pytest.approx(p.rs/6.2)
    assert replace(p,epsilon_mode='global').epsilon == pytest.approx(1.9/6.2)
    assert replace(p,lengths_mode='q_gradient').Lq == pytest.approx(1.5*p.rs)


def test_profile_and_efficiency():
    assert profile(.1247,'A') == profile(.1,'A') == (110200.,.01904)
    j,d=profile(.1247,'B')
    assert j == pytest.approx(220306.74)
    assert d == pytest.approx(.01988513)
    assert efficiency(1)==pytest.approx(.151)
    assert efficiency(2)==pytest.approx(.28+.06*math.exp(-.5))
    assert efficiency(2-1e-8)==pytest.approx(.316,abs=1e-7)
    for k in ('A','B'):
        w=breakpoint(k); assert w/profile(w,k)[1]==pytest.approx(2)


def test_terms():
    p=Physics();w=.1247
    assert rhs(w,p,'A',on=False)==rhs(w,p,'B',.02,on=False)
    _,d=profile(w,'A')
    _,_,zero=terms(w,p,'A')
    assert zero<0
    assert terms(w,p,'A',offset=d)[2]/zero==pytest.approx(math.exp(-1))
    assert terms(w,replace(p,current_factor=2.),'A')[2]==pytest.approx(2*zero)
    with pytest.raises(ValueError): terms(0,p,'A')


@pytest.mark.parametrize('k,expected',[('A',.011188556669107836),('B',.006979545641728605)])
def test_control(k,expected):
    p=Physics();s=Settings()
    q=quadrature(.1247,p,k,s)
    r=solve(.1247,p,k,s)
    assert q==pytest.approx(expected,rel=1e-8)
    assert r['status']=='event_reached'
    assert abs(r['stop_s']/q-1)<1e-5


def test_switch_and_failures():
    p=Physics();s=Settings();on=2/1021.7582426484306
    a=solve(.1247,p,'A',s,0,on);b=solve(.1247,p,'B',s,0,on)
    assert a['status']==b['status']=='event_reached'
    assert a['w_at_on_m']==pytest.approx(b['w_at_on_m'],rel=1e-12)
    assert a['stop_s']>on and b['stop_s']>on
    r=solve(.0011,p,'A',s,0,.001)
    assert r['status']=='event_before_on' and r['w_at_on_m'] is None
    r=solve(.1247,p,'A',replace(s,s_end=1e-6))
    assert r['status']=='horizon_reached' and r['stop_s'] is None
    with pytest.raises(ValueError): solve(.001,p,'A',s)
    with pytest.raises(ValueError): Settings(rtol=float('nan'))


def test_table():
    rows=read_table()
    assert {r['offset_m'] for r in rows}=={0,.01,.02}
    assert {r['delay_seconds'] for r in rows}=={0,2}
    a=next(r for r in rows if (r['w0_m'],r['offset_m'],r['delay_seconds'])==(.1247,0,0))
    assert a['tA_pub_seconds']/a['tB_pub_seconds']==pytest.approx(1.617659544361115)
    b=next(r for r in rows if (r['w0_m'],r['offset_m'],r['delay_seconds'])==(.2047,.02,2))
    assert b['tA_pub_seconds']==65.342 and b['tB_pub_seconds']==40.134


def test_full_audit(tmp_path):
    result=audit(out=tmp_path/'new')
    assert result['primary']['within_5']==result['primary']['completed']==10
    assert result['primary']['rms_pct']==pytest.approx(.9252,abs=.001)
    assert result['tau_calibrated_seconds']==pytest.approx(1021.758,rel=1e-6)
    assert result['convergence_max_relative_error']<1e-5
    assert result['convergence_failures']==0
    assert all(g['completed']==20 for g in result['groups'])
    group=next(g for g in result['groups'] if g['offset_m']==0 and g['delay_seconds']==2)
    assert group['rms_post_pct']==pytest.approx(15.1448,abs=.01)
    assert group['rms_event_pct']==pytest.approx(1.8341,abs=.01)
    with pytest.raises(FileExistsError): audit(out=tmp_path/'new')
