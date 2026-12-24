"""Run with python -B verify.py or python -B verify.py second. Stdlib only."""
import json,sys,subprocess,os
from fractions import Fraction as F
os.chdir(os.path.dirname(os.path.abspath(__file__)))
if not __debug__:raise RuntimeError("Enable assertions")
paths=['move1.0','path1.01','path1.02','move1.03','move1.05','slope13_1.06_1.05','slope13_1.06_1.06038']
right=F(95,100)
for name,N in zip(paths,[9,9,9,11,13,13,13]):
 r=json.load(open(name+'.json'))
 assert (r['N'],r['T'],r['L'])==(N,10,N//2)
 assert all(len(a)==sum(N+1-2*k for k in range(N//2+1)) and all(len(v)==9 and all(type(x)==int for x in v) for v in a) for a in [r['V']]+r['transport'])
 lo,hi=sorted(map(F,[r['d'],r['D']]))
 assert right==lo<hi
 if name=='move1.0':assert hi==1
 right=hi
assert right==F(106038,100000)
a=json.load(open('prior/axis93.json'));b=json.load(open('prior/transportB0.95.json'))
assert (a['d'],a['g'],a['N'],a['K'])==('0.93','2.999999',19,13)
assert (b['d'],b['D'],b['N'])==('0.95','0.93',21)
assert 14142135**2<2*10**14
h=141421356237309504880168872420969807856967187537694
assert h*h<2*10**100<(h+1)**2
def run(*args,cwd='.'):
 subprocess.run([sys.executable,'-IS',*args],cwd=cwd,check=True)
if sys.argv[1:]==['second']:run('independent.py',*[x+'.json' for x in paths])
else:
 run('ASLrational.py','axis93.json',cwd='prior')
 run('strong.py','transportB0.95.json',cwd='prior')
 run('uplift.py')
 run('exact.py',*[x+'.json' for x in paths])
import gap4
for method in [1,2]:gap4.gap(json.load(open('move1.0.json')),F(2999,1000),method)
print("Coverage and TT refinement passed.")
