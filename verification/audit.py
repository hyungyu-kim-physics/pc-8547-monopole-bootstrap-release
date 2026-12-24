"""External audit without importing a witness generator or sign checker."""
from pathlib import Path
from collections import Counter
from fractions import Fraction as Q
import csv,json
assert __debug__
root=Path(__file__).resolve().parents[1]
base=root/'certificates'
def read(path):return json.loads((base/(path+'.json')).read_text())
z=read('work/primal/P13')
assert Q(z['d'])==Q(221,200) and z['N']==13
assert len(z['atoms'])==len(z['P'])==sum((5 if i%2 else 4) for i in range(14) for j in range((13-i)//2+1))==252
assert all(len(row)==252 and all(type(v)==int for v in row) for row in z['P'])
S=Counter();tt=[]
for tag,c,l,x,w in z['atoms']:
 assert tag=='p' and type(l)==int and l>=0 and Q(w)>0
 a,b=divmod(c,3)
 assert (-1)**l==[1,1,-1][a]*[1,1,-1][b]
 assert Q(x)>Q(1,2) and (not l or Q(x)>=l+1)
 if a==b==1 and l==0:tt.append(Q(x))
 S[c]+=1
assert set(S)==set(range(9)) and min(tt)==3
print('primary counts',sorted(S.items()),'TT',min(tt))
files=['prior/base/'+s for s in 'move1.0 path1.01 path1.02 move1.03 move1.05 slope13_1.06_1.05 slope13_1.06_1.06038'.split()]+['prior/work/witness19_1.085_1.06038','work/extend']
left=Q('0.95')
for f,n,end in zip(files,[9,9,9,11,13,13,13,19,19],'1 1.01 1.02 1.03 1.05 1.06 1.06038 1.085 1.08775'.split()):
 r=read(f)
 assert sorted(map(Q,(r['d'],r['D'])))==[left,Q(end)]
 assert (r['N'],r['L'],r['T'])==(n,n//2,12 if n==19 else 10)
 for a in [r['V']]+r['transport']:
  assert len(a)==(n//2+1)*(n//2+2) and all(len(v)==9 and all(type(i)==int for i in v) for v in a)
 print(f,left,Q(end));left=Q(end)
# Equality of degree-four polynomials from five unisolvent rational tests.
def evalpath(t,r):
 a=[r['V']]+r['transport'];assert len(a)==5
 return [sum(t**i*x for i,x in enumerate(col)) for col in zip(*[sum(rows,[]) for rows in a])]
j=read('work/joint1.0875')
for t in map(Q,range(-2,3)):
 assert evalpath(t,r)==[10000*v for v in evalpath((11*t-1)/10,j)]
rows=list(csv.reader((root/'data/Rank3.csv').open()))[1:]
assert len(rows)==252 and [sum(map(int,col)) for col in list(zip(*rows))[3:]]==[968,184,78,50]
print('Audit PASS')
