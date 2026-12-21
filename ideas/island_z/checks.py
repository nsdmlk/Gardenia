"""Independent numerical checks, mode truncation, identifiability and bounds."""
from math import pi

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import minimize_scalar

from probe import (AMP, CHANNELS, HERE, MODES, PAR, PREF, STOP, TAU, WIDTHS,
                   baseline, coupling, linear_weights, model, moments, run,
                   speed, witness, write, restricted)


def check_envelope():
    """Outward analytic bounds on each interval, evaluated in float64.

    Bound the positive contributions from above and magnitudes of losses
    from below. Include both one-sided values of the efficiency at its jump.
    """
    p = PAR
    edges = np.linspace(STOP, max(WIDTHS), 100_001)
    l, u = edges[:-1], edges[1:]
    Hmax, Jmax = [], []
    for ch in CHANNELS:
        def profile(w):
            if ch[0] == 'A':
                return 110200., .01904
            return 894200.*w+108800., .0079*w+.0189
        jl, dl = profile(l)
        xu = u/profile(u)[1]
        xl = l/dl
        # x=W/d(W), d, j and the blend are positive nondecreasing.
        def blend(x):
            return np.where(x<2, .3*x, np.exp(-1/x))
        eta_min = .07*xl**2*(1-blend(xu)) + .34*blend(xl)
        cd_min = (16*4e-7*pi**1.5*p.lq*p.current_factor*dl*jl*eta_min
                  *np.exp(-(model(ch).offset_m/dl)**2)/(p.btheta*u**2))
        factor = np.sqrt(p.epsilon)*p.beta_p*p.lq/p.lp
        bs_max = factor*((u**2/(u**2+(.01*p.rs)**2)
                          + u**2/(u**2+28*(.02*p.rs)**2))/l - (.015*p.rs)**2/u**3)
        v_min = (p.m/p.rs + l/(2.44*p.a_m**2)+cd_min-bs_max)*p.rs**2/TAU
        assert v_min.min() > 0
        h = PREF*u/(l**2+(.01*p.rs)**2)/v_min
        for i in np.linspace(0,len(l)-1,300,dtype=int):
            w = (l[i]+u[i])/2
            assert v_min[i] <= speed(model(ch),w)
            assert h[i] >= coupling(w)/speed(model(ch),w)
        Hmax.append(max(h))
        Jmax.append(max(h*u*u))
    print(f'Cell bounds H <= {max(Hmax):.8f}, W^2 H <= {max(Jmax):.8f} m2')
    assert max(Hmax)<.45 and max(Jmax)<.0102
    print('Single-run conservative bound (chi=.1), us',
          1e6*.0102*AMP/np.sqrt(10)/(4*pi**2*.1))


def time_solver(ch, w0, chi, b, k):
    """Independent physical-time ODE carrying every mode as a state."""
    m = model(ch)
    n2 = np.arange(1., len(b)+1)**2
    tau = w0**2/(4*pi*pi*chi)
    def rhs(t, y):
        w = max(y[0], STOP)
        return np.r_[-speed(m, w)+coupling(w)*(k@y[1:]),
                     -4*pi*pi*chi*n2/w**2*y[1:]]
    def event(t, y):
        return y[0]-STOP
    event.terminal = True
    event.direction = -1
    # For the primary and slow reference cases the profiles have died away
    # well before the model discontinuity. Finish with scalar quadrature.
    sol = solve_ivp(rhs, [0, 36*tau], np.r_[w0, b], events=event, method='Radau',
                    rtol=1e-10, atol=1e-14, max_step=tau/2)
    assert sol.success and sol.y[0,-1] > m.breakpoint
    assert np.linalg.norm(sol.y[1:,-1]) < 2e-13
    return sol.t[-1]+baseline(ch,sol.y[0,-1])-baseline(ch,w0)


def independent_checks():
    a, k, z = moments(MODES)
    b = witness(z,[a,k])
    assert np.max(np.abs(np.array([a,k])@b))<1e-14
    # Direct angular integration of the mask and evaluation of Poisson identity.
    for j in range(1, MODES+1):
        radial = lambda angle: np.sin(j*pi*np.cos(angle/2))/(j*pi)
        area = quad(radial,0,pi)[0]/2
        helicity = quad(lambda angle: np.cos(angle)*radial(angle),0,pi)[0]*1.5
        assert abs(area-a[j-1]) < 1e-12 and abs(helicity-k[j-1])<1e-12
    q = lambda s: (k*b)@np.exp(-np.arange(1, MODES+1)**2*s)
    assert abs(quad(q,0,np.inf,epsabs=1e-14)[0]-z@b)<1e-13
    peak = minimize_scalar(lambda s:-q(s),bounds=(0,3),method='bounded')
    print('Q_peak, Gamma_peak', -peak.fun, peak.x)
    print('max |h| at t=0',max(abs(b@np.cos(pi*np.outer(
        np.arange(1,MODES+1),np.linspace(0,1,2001))))))
    errs, refinement = [], []
    for ch in CHANNELS:
        for w in (min(WIDTHS), .145, max(WIDTHS)):
            for chi in (.01,.1):
                sign = 1 if ch[0]=='A' else -1
                slow = run(ch,w,chi,sign*b*k,tight=True,end=44.)
                base = run(ch,w,chi,sign*b*k)
                errs.append(abs(time_solver(ch,w,chi,sign*b,k)-base.delta))
                refinement.append(abs(base.delta-slow.delta))
    print('36 Radau differences max ns', max(errs)*1e9,
          'refinement max ns',max(refinement)*1e9, flush=True)
    assert max(errs)<1.e-10 and max(refinement)<1.e-11
    assert run('A0',.145,.1,b*k,gamma=0.).delta==0
    assert abs(baseline('A0',.1247)-11.432)<1e-10


def variation():
    rows = []
    for kernel in ('helical','tapered','centre'):
        for n in (3,4,6,12,24):
            a,k,z = moments(n,kernel)
            b = witness(z,[a,k])
            assert abs(b).sum() < .5
            t = run('A0',.145,.1,b*k)
            rows.append(dict(kernel=kernel, modes=n, max_abs_bound=sum(abs(b)),
                             Z=z@b, shift_us=t.delta*1e6))
    write('sensitivity.csv',rows)
    print('Truncation and kernel check OK',flush=True)


def nonunique():
    """Construct a profile with Z=Q=area=0 but a nonzero linear timing effect."""
    rows = []
    for chi in (.1,.01,.001,.0001):
        n=6
        a,k,z=moments(n)
        w,ch=.145,'A0'
        grad=linear_weights(ch,w,chi,n)*k
        b=witness(grad,[a,k,z])
        assert max(abs(np.stack([a,k,z])@b))<1e-12
        r=run(ch,w,chi,k*b,tight=True)
        r2=run(ch,w,chi,-k*b,tight=True)
        assert abs((r.delta-r2.delta)/2-grad@b)<max(2e-11,abs(grad@b)*.0002)
        ratio=np.linalg.norm(restricted(grad,[a,k,z]))/np.linalg.norm(restricted(grad,[a,k]))
        rows.append(dict(chi_m2_s=chi, restricted_ratio=ratio, linear_us=1e6*(grad@b),
                        half_gap_us=5e5*(r.delta-r2.delta),
                        **{f'b{j+1}':v for j,v in enumerate(b)}))
    print('Equal Z countertest (chi, us)',[(r['chi_m2_s'],r['half_gap_us']) for r in rows])
    write('counterexample.csv',rows)


def random_check():
    # These profiles are not chosen to maximize the candidate moment.
    rng=np.random.default_rng(20261221)
    a,k,z=moments(MODES)
    rows=[]
    for i in range(120):
        w=float(rng.choice(WIDTHS))
        ch=str(rng.choice(CHANNELS))
        b=witness(rng.normal(size=MODES),[a,k])
        assert abs(b).sum()<.5
        for chi in (.1,.001):
            tau=w*w/(4*pi*pi*chi)
            pred=1e6*tau*(z@b)*coupling(w)/speed(model(ch),w)
            direct=run(ch,w,chi,k*b)
            rows.append(dict(sample=i,chi_m2_s=chi,channel=ch,width_mm=round(w*1e3,4),
                             predicted_us=pred,actual_us=direct.delta*1e6))
    write('random.csv',rows)
    for chi in (.1,.001):
        x,y=np.array([(r['predicted_us'],r['actual_us'])
                      for r in rows if r['chi_m2_s']==chi]).T
        print('120 held-out profiles',chi,'relative L2 error (%)',
              100*np.linalg.norm(x-y)/np.linalg.norm(y),'wrong signs',np.sum(x*y<0),
              'max abs error (us)',abs(x-y).max())


if __name__=='__main__':
    check_envelope()
    independent_checks()
    variation()
    nonunique()
    random_check()
