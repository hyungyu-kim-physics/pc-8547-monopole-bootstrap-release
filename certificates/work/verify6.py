import os,sys,hashlib,json,subprocess
from pathlib import Path
from fractions import Fraction as Q
if not __debug__:raise RuntimeError('Assertions required')
os.chdir(Path(__file__).resolve().parent)
f=Path('extend.json')
assert hashlib.sha256(f.read_bytes()).hexdigest()=='ec2dc9fea950c5a51fa42326b865d42c7b9fd1c62508cf59e8653207380bd947'
r=json.loads(f.read_text())
assert [r[x] for x in ['N','T','L','d','D']]==[19,12,9,'1.08775','1.085']
assert len(r['transport'])==4
for a in [r['V']]+r['transport']:
 assert len(a)==110 and all(len(b)==9 and all(type(i)==int for i in b) for b in a)
p=['P11.json','P11a.json','P13.json','P13a.json']
for name,d,n in zip(p,['1.105','1.07','1.105','1.095'],[11,11,13,13]):
 z=json.load(open('primal/'+name))
 assert Q(z['d'])==Q(d) and z['N']==n
 assert len(z['atoms'])==len(z['P'])==9*((n+1)//2)*((n+3)//2)//2
 assert all(u[0]=='p' and Q(u[3])>0 for u in z['atoms'])
v=json.load(open('signed/high.json'))
assert [v[k] for k in ['N','g','ng','u','z']]==[7,'2',2,0,'4'] and len(v['V'])==26
def run(*a,cwd='.'):
 print(cwd,*a,flush=True);subprocess.run([sys.executable,'-B',*a],cwd=cwd,check=True)
m=sys.argv[1:] or ['prior','dual','signed','primal']
assert set(m)<=set(['prior','dual','signed','primal','shape'])
if 'prior' in m:run('verify5.py',cwd='../prior/work')
if 'dual' in m:
 for i,name in enumerate(['exact.py','independent.py']):
  run('-IS',name,str(f));run('-S','band.py',str(f),str(i))
if 'signed' in m:
 run('-S','check4D.py')
 for v in ['interval.py','interval_alt.py']:run('-S',v,cwd='signed')
if 'primal' in m:
 for name in p:run('check.py',name,cwd='primal')
 run('alt.py',p[0],cwd='primal')
 run('multi.py',p[2],p[3],p[1],cwd='primal')
 run('robust.py',cwd='primal')
print('PASS',*m)
