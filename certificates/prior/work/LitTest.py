"""Separate exact algebraic tests. Run from work with base in sibling directory."""
from fractions import Fraction as F
import sys,json,itertools,math
from pathlib import Path
sys.dont_write_bytecode=True
base=Path(__file__).resolve().parent.parent/'base'
sys.path.insert(0,str(base))
import exact
from independent import levels
for n in [2,6]:
 def p(a,b,c,d):
  X=(a==b)*(c==d);Y=(a==c)*(b==d);Z=(a==d)*(b==c)
  return [F(X,n),F(Y+Z,2)-F(X,n),F(Z-Y,2)]
 def k(n):return [[F(1,n),F(n+1,2)-F(1,n),F(n-1,2)],[F(1,n),F(1,2)-F(1,n),F(-1,2)],[F(1,n),-F(1,2)-F(1,n),F(1,2)]]
 C=k(n)
 for a,b,c,d in itertools.product(range(n),repeat=4):
  P=p(a,b,c,d)
  assert p(a,b,c,d)==[P[0],P[1],-p(b,a,c,d)[2]]
  assert p(c,b,a,d)==[sum(x*y for x,y in zip(P,col)) for col in zip(*C)]
 for a,b,c,d in [(a,b,c,d) for a in range(n) for b in range(n) for c in range(n) for d in range(n)]:
  # reflected ordering acts on |dc>
  for i in range(3):
   assert sum(p(a,b,h,g)[i]*p(g,h,c,d)[i] for g,h in itertools.product(range(n),repeat=2))==p(a,b,c,d)[i]
 print('delta permutation and projector tests',n,flush=True)
for l in range(15):
 for x in ([F(1,2)+F(1,10**20),F(3)] if not l else [F(l+1),l+F(13,12)]):
  R,D=exact.family(l,x,10)
  assert (R,D)==levels(l,x)
  assert D>0 and min(v for r in R for v in r.values())>=0
print('two recurrences and positivity at 30 rational samples passed')
for f in ['move1.0','path1.01','path1.02','move1.03','move1.05','slope13_1.06_1.05','slope13_1.06_1.06038']:
 p=json.load(open(base/(f+'.json')))
 W=exact.weights(p,0)
 assert min(r[0] for r in W)>0
 neg={**p,'V':[[-x for x in row] for row in p['V']]}
 assert exact.weights(neg,0)[0][0]<0
 print(f,'identity and adverse sign reversal passed',flush=True)
