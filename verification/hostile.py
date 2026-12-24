"""Supplemental RC check from a separate directory. Pass the extracted release root."""
from pathlib import Path
from fractions import Fraction as Q
from collections import Counter
import sys,json
root=Path(sys.argv[1])/'certificates'
p=65537
assert all(p%i for i in range(2,257))
def determinant(a):
 n=len(a);a=[[u%p for u in r] for r in a];d=1
 for i in range(n):
  k=next(k for k in range(i,n) if a[k][i])
  if k!=i:a[i],a[k]=a[k],a[i];d=-d
  d=d*a[i][i]%p
  q=pow(a[i][i],-1,p);v=a[i][i+1:]
  for k in range(i+1,n):
   r=a[k];scale=q*r[i]%p
   r[i+1:]=[(x-scale*y)%p for x,y in zip(r[i+1:],v)]
 return d
files=sorted((root/'prior/work').glob('P*.json'))+sorted((root/'work/primal').glob('P*.json'))
assert len(files)==7
for f in files:
 r=json.loads(f.read_text());n=len(r['atoms']);tt=[];s=set()
 assert n==sum((k//2+1)*(4+k%2) for k in range(r['N']+1))
 for a,c,l,x,w in r['atoms']:
  assert a=='p' and c in range(9) and l%2==int(c in [2,5,6,7]) and Q(w)>0
  assert Q(x)>Q(1,2) and (l==0 or Q(x)>=l+1) and l>=0
  if l==0 and c==4:tt.append(Q(x))
  s.add((c,l,Q(x)))
 assert len(s)==n and min(tt)>=3
 det=determinant(r['P'])
 assert det
 print(f.stem,r['N'],r['d'],n,'minimum TT',min(tt),'det P mod',p,det,flush=True)
# Strictly outward rational envelopes from the P13 table
assert Q('0.00348')/(1-Q('0.000000177')) < Q('0.003481')
print('PASS')
