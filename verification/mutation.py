"""Reject corrupt data in a disposable copy. Never touches original witnesses."""
from tempfile import TemporaryDirectory
from pathlib import Path
import json,subprocess,sys,shutil
root=Path(sys.argv[1]).resolve()
with TemporaryDirectory() as td:
 t=Path(td);v=t/'verification';v.mkdir()
 shutil.copy(root/'verification/audit.py',v)
 shutil.copytree(root/'certificates',t/'certificates')
 shutil.copytree(root/'data',t/'data')
 for rel,mutate in [
 ('work/primal/P13.json',lambda r:r['atoms'][0].__setitem__(4,'-1')),
 ('work/primal/P13.json',lambda r:r['atoms'][0].__setitem__(2,1)),
 ('work/primal/P13.json',lambda r:next(x for x in r['atoms'] if x[1:3]==[4,0]).__setitem__(3,'2.99999999999999999999999999999999')),
 ('prior/base/move1.0.json',lambda r:r.__setitem__('D','0.951')),
 ('work/extend.json',lambda r:r['transport'][2][50].__setitem__(3,r['transport'][2][50][3]+1))]:
  f=t/'certificates'/rel;s=f.read_bytes();r=json.loads(s);mutate(r);f.write_text(json.dumps(r))
  proc=subprocess.run([sys.executable,'-IS',str(v/'audit.py')],capture_output=True)
  assert proc.returncode and b'AssertionError' in proc.stderr
  print(rel,'rejected',proc.stderr.decode().splitlines()[-3].strip())
  f.write_bytes(s)
