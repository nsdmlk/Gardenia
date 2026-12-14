"""Independent numerical cross-check of GDN-C01-034 via public RHS and adaptive quadrature."""
import csv,json
from pathlib import Path
from scipy.integrate import solve_ivp,quad
from gardenia.physics.mre import MagneticIsland,MREParameters
root=Path(__file__).parent
tau=json.loads((root.parent/'closure/evidence/extended/calibration.json').read_text())['tau_r_seconds']
with (root.parents[1]/'src/gardenia/data/table2.csv').open() as fp:
    raw=list(csv.DictReader(fp))
def verify(offset,i):
    p=MREParameters()
    on=MagneticIsland(p,'A',offset)
    off=MagneticIsland(p,'A',offset,False)
    def extract(delay):
        s=sorted((float(a['w0_m']),float(a['tA_pub_seconds'])) for a in raw if float(a['delay_seconds'])==delay and float(a['offset_m'])==offset)
        return s[i][0],s[i+1][0],s[i+1][1]-s[i][1]
    a,b,x=extract(0)
    y=extract(2)[2]
    u,v=[solve_ivp(lambda t,w:[off(0,w[0])/tau],(0,2),[w],method='DOP853',rtol=1e-12,atol=1e-15).y[0,-1] for w in [a,b]]
    def t(w):return -tau/on(0,w)
    M=quad(lambda w:tau/(off(0,w)-on(0,w)),u,v)[0]
    c=(quad(t,a,b)[0]-x)/M
    return c,y/(quad(t,u,v)[0]-c*M)
rows=[verify(*pair) for pair in [(0,4),(.02,1),(0,6),(.02,3)]]
print(rows)
assert rows[0][1]>rows[1][1] and rows[2][1]<rows[3][1]
