from subprocess import run
import time,resource,sys,os,json
from pathlib import Path
def test(name,args,file):
 t=time.monotonic()
 out=run([sys.executable,'-B','-S']+args,capture_output=True,check=True)
 print(name,round(time.monotonic()-t,3),resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,Path(file).stat().st_size if file else len(out.stdout),flush=True)
 if file:print(out.stdout.decode().strip(),flush=True)
 return out.stdout
if __name__=='__main__':
 import csv
 f=sys.argv[1]
 for method in ['scalar_check.py','scalar_alt.py']:test(method,[method,f],f)
 def csvread(b):return list(csv.reader(b.decode().splitlines()))[1:]
 X=csvread(test('R5',['../../prior/work/tail5.py','../../prior/base'],None))
 Y=csvread(test('R6',['rank3.py','../../prior/base'],None))
 assert len(X)==len(Y)==252 and [x[:6] for x in Y]==X
 for u in list(zip(*Y))[3:]:
  a=list(map(int,u));print('sum max zero',sum(a),max(a),a.count(0))
