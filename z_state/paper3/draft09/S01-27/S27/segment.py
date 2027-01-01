"""Additional checks along two lines, not a search for the worst case."""
from joint import test,here,schemes,csv,Pool
def point(a):
 pair,m,n,lam=a
 b,p=(3,1) if pair=='B' else (400,100)
 C,H=(test((pair,side,m,n,-sign*b*lam,sign*p*lam)) for side,sign in [('C',1),('H',-1)])
 return dict(pair=pair,method=m+str(n),fraction=lam,dw_nm=1e9*(C['Wend_m']-H['Wend_m']),dt_us=1e6*(C['T12_s']-H['T12_s']))
if __name__=='__main__':
 jobs=[(pair,m,n,t) for pair,ends in [('B',[.72,.73]),('S22',[.81,.82])] for m,n in schemes for t in ends]
 with Pool(2) as pool:vals=pool.map(point,jobs)
 with open(here/'segment.csv','w',newline='') as f:
  wr=csv.DictWriter(f,fieldnames=vals[0]);wr.writeheader();wr.writerows(vals)
 for i,v in enumerate(vals):
  print(*v.values())
  assert (-1)**i*v['dw_nm']>0 and (-1)**i*v['dt_us']>0
 print('PASS')
