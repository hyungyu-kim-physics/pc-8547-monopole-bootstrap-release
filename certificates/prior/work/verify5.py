"""Run from work. Standard library proof replay. No optimized Python."""
import json,hashlib,subprocess,sys,os
from pathlib import Path
from fractions import Fraction
if not __debug__:raise RuntimeError("Disable -O and PYTHONOPTIMIZE")
os.chdir(Path(__file__).resolve().parent)
f=Path("witness19_1.085_1.06038.json")
assert hashlib.sha256(f.read_bytes()).hexdigest()=="31548e24dba52eac6016f5e4d153ae8bda86ea05d1730d565264cf023ab24ca6"
r=json.loads(f.read_text())
assert [r[k] for k in ('N','T','L','d','D')]==[19,12,9,'1.085','1.06038']
assert len(r['transport'])==4
for a in [r['V']]+r['transport']:
 assert len(a)==110 and all(len(b)==9 and all(type(x)==int for x in b) for b in a)
data=['P1028.json','P103.json','Primal9.json']
for name,d in zip(data,["1.028","1.03","1.06038"]):
 z=json.load(open(name))
 assert Fraction(z["d"])==Fraction(d) and z["N"]==9 and z["T"]==16
 assert len(z["P"])==len(z["atoms"])==135
 assert all(len(v)==135 and all(type(x)==int for x in v) for v in z["P"])
 assert all(x[0]=='p' and Fraction(x[3])>0 for x in z['atoms'])
print("Shape and interval endpoints passed",flush=True)
def run(*a):
 print(*a,flush=True)
 subprocess.run([sys.executable,'-B','-S',*a],check=True)
mode=sys.argv[1:] or ['base','dual','primal','checks']
assert set(mode)<=set(['base','dual','primal','checks','shape'])
if 'base' in mode:
 run('../base/verify.py');run('../base/verify.py','second')
if 'dual' in mode:
 for v in ['exact.py','independent.py']:run('-I',v,str(f))
if 'primal' in mode:
 for v in ['primal5.py','altprimal.py']:run(v,data[-1])
 for v in ['complete.py','fullalt.py']:
  for x in data:run(v,x)
if 'checks' in mode:
 run("LitTest.py");run("angular_flow.py")
print("PASS",*mode)
