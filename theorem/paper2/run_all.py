from pathlib import Path
import subprocess,sys
root=Path(__file__).resolve().parent
out=root/'rerun'
out.mkdir(exist_ok=True)
for name in ('chains','uniform','weighted','sharp','priority'):
    result=subprocess.check_output([sys.executable,'-I',str(root/'code'/(name+'.py'))],text=True)
    (out/(name+'.txt')).write_text(result,encoding='utf8')
    expected=(root/'reference'/(name+'.txt')).read_text(encoding='ascii')
    if expected.strip()!=result.strip():raise SystemExit('DIFF: '+name)
    print(name,'MATCH',flush=True)
