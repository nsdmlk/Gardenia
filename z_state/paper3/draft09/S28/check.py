import csv
def read(f):
 with open(f+'.csv') as a:return list(csv.DictReader(a))
ref=next(r for r in read('direct') if float(r['xi'])==.001 and r['step_us']=='1')
p={r['case']:r for r in read('preparation') if r['ng']=='96'}
assert len(p)==7
for k,v in [('peak_sample_nm','max_dW_nm'),('end_nm','dW0_nm')]:
 assert abs(float(p['lin'][k])-float(ref[v]))<1e-9
print('Linear S25 match at xi=.001 m/s, to <1e-9 nm')
rows=read('step')
t={(r['W_m'],r['case'],r['kind'],int(r['n'])):float(r['gap_nm']) for r in rows if float(r['t_us'])==1000}
assert len(t)==56
for method,n in [('FV',256),('FV',128),('SP',48)]:
 err=max(abs(t[w,c,method,n]-v) for (w,c,me,num),v in t.items() if me=='SP' and num==96)
 print(method,n,'max diff vs SP96 at 1ms [nm]',err)
 if n==256:assert err<8e-6
 if n==48:assert err<5e-9
for r in read('paired'):
 assert abs(float(r['observed_order'])-int(r['order']))<.02
 assert float(r['gap1ns_nm'])*float(r['leading_nm'])>0
assert len(read('paired'))==28
assert len(read('traces'))==1010
print('PASS')
