"""Check the immutable package, then compare a freshly computed working copy.
Run: python compare.py [path/to/repeat]. Use no -O.
"""
from pathlib import Path
import csv, hashlib, math, re, sys, zipfile

if not __debug__:
    raise RuntimeError("Assertions required")
root=Path(__file__).resolve().parents[1]
src=root/"original"
for m in ["FILES.sha256", "evidence/SHA256SUMS", "S20/SHA256SUMS",
          "S21/SHA256SUMS", "S22/SHA256SUMS"]:
    manifest=src/m
    lines=manifest.read_text().splitlines()
    for line in lines:
        digest,name=line.split(maxsplit=1)
        path=(manifest.parent/name).resolve()
        assert path.is_relative_to(src) and hashlib.sha256(path.read_bytes()).hexdigest()==digest, name
    print(m,len(lines),"OK")
with zipfile.ZipFile(src/"Gardenia_Paper3_DRAFT04_Overleaf.zip") as z:
    assert z.testzip() is None
    names=[i.filename for i in z.infolist() if not i.is_dir()]
    assert len(names)==10
    for name in names:
        path=(root/"overleaf"/name).resolve()
        assert path.is_relative_to(root/"overleaf") and z.read(name)==path.read_bytes()
    print("Overleaf",len(names),"OK")
for name in ["run.py","sim.py"]:
    print(name,"checks == S22:",(src/"checks"/name).read_bytes()==(src/"S22"/name).read_bytes())
if len(sys.argv)==1:
    sys.exit(0)
work=Path(sys.argv[1])
def read(f):
    with f.open() as h:
        return list(csv.reader(h))
def compare(path,keys,tol,count=None):
    left,right=read(src/path),read(work/path)
    assert left[0]==right[0] and len(left)==len(right)
    assert count is None or len(left)==count+1
    maxima=dict.fromkeys(left[0][keys:],0.)
    for i,(a,b) in enumerate(zip(left[1:],right[1:],strict=True),1):
        assert len(a)==len(b)==len(left[0]) and a[:keys]==b[:keys],(path,i)
        for col in range(keys,len(a)):
            if not a[col] and not b[col]:
                continue
            x,y=float(a[col]),float(b[col])
            assert math.isfinite(x) and math.isfinite(y)
            key=left[0][col]
            maxima[key]=max(maxima[key],abs(x-y))
            if tol is not None:
                assert abs(x-y)<tol,(path,i,key,x,y)
    print(path,len(left)-1,"max abs differences",", ".join(f"{k}={v:.4g}" for k,v in maxima.items()))
prefix="evidence/z_state/paper3/"
compare(prefix+"02-proof/profiles.csv",2,1e-6)
compare(prefix+"02-proof/widths.csv",5,1e-5)
path=prefix+"05-threshold/paths.csv"
# Illustrative long trajectories have no declared cross-platform tolerance.
# Report discrepancies separately from the first 3 ms and from the plotted pair.
compare(path,4,None)
pairs=list(zip(read(src/path)[1:],read(work/path)[1:],strict=True))
for label,choose in [("early",lambda r: float(r[4])<=.003),
                     ("Fig. 2",lambda r: r[0]=="96" and r[2]=="0.1")]:
    diffs=[abs(float(a[7])-float(b[7])) for a,b in pairs if choose(a)]
    print(label,"max |width delta| (nm)",max(diffs))
compare("S21/checks.csv",6,1e-4,66)
compare("checks/time.csv",6,1e-4,28)
compare("S22/data.csv",4,.001,28)
compare("S22/extra.csv",4,.001,36)
for stem in ["16-spatial-chi/static","16-spatial-chi/grids","18-information/results",
             "19-phase/robust","19-phase/results","19-phase/location","19-phase/checks"]:
    def numbers(p):
        return [float(v) for v in re.findall(r"(?<![A-Za-z])[-+]?(?:\d*\.\d+|\d+\.?)(?:[Ee][-+]?\d+)?",p.read_text())]
    a,b=numbers(src/(prefix+stem+".txt")),numbers(work/(prefix+stem+".out"))
    assert len(a)==len(b) and all(math.isclose(x,y,abs_tol=1e-7,rel_tol=1e-6) for x,y in zip(a,b))
    print(stem,len(a),"max |delta|",max(abs(x-y) for x,y in zip(a,b)),
          "max |delta|/max(1,|reference|)",max(abs(x-y)/max(1,abs(x)) for x,y in zip(a,b)))
print("PASS")
