"""Exact adaptive Bernstein check on compactified half-lines. Standard library."""
import json,glob
from fractions import Fraction as F
from math import comb
def K(n):
 a=F(1,n);h=F(1,2)
 return [[a,(n+1)*h-a,(n-1)*h],[a,h-a,-h],[a,-h-a,h]]
leaves=[]
def positive(w,depth=0):
 if min(w)>0:leaves.append(min(w));return depth
 if depth>=32 or min(w[0],w[-1])<=0:raise ValueError("failed positivity")
 l=[w[0]];r=[w[-1]]
 while len(w)>1:
  w=[(x+y)/2 for x,y in zip(w,w[1:])]
  l.append(w[0]);r.append(w[-1])
 return max(positive(l,depth+1),positive(r[::-1],depth+1))
def test(path):
 z=json.load(open(path));v=z['v'];N=z['N'];d=F(z['d']);g=F(z['g'])
 assert F(1,2)<=d and F(1,2)<=g<=3 and len(v)==9*(N+1)
 A,B=K(6),K(2);dep=0
 for c in range(9):
  b=F(14142135,10**7)*(2 if ((c%3==2)^(c//3==2)) else g if c==4 else F(1,2))
  w=[v[n*9+c]-(-1)**n*sum(A[i//3][c//3]*B[i%3][c%3]*v[n*9+i] for i in range(9)) for n in range(N+1)]
  y=[[F(1)]+[F(0)]*N]
  for n in range(N):
   h=[sum(F(comb(2*i,i),4**i)*y[n-i][j] for i in range(n+1)) for j in range(N+1)]
   y.append([(b*h[j]+(h[j-1] if j else 0)-(n+2*d)*y[n][j])/(n+1) for j in range(N+1)])
  p=[sum(y[n][j]*w[n] for n in range(N+1)) for j in range(N+1)]
  if c==0:
   identity=sum(t*(-b)**j for j,t in enumerate(p))
   assert identity>0
  if c==4 and 's' not in z:
   # Bernstein lower bound on [0,b], shifted backwards from b
   lower=min(sum(p[j]*(-b)**j*F(comb(i,j),comb(N,j)) for j in range(i+1)) for i in range(N+1))
   assert lower<0
   print("TT weight lower",float(-6*identity/lower))
   if path=="best0.91.json":print("exact", -6*identity/lower)
  if c==4 and 's' in z:
   assert z['s']>0 and g==F(1,2)
   p[0]+=z['s']*(F(42426405,10**7)-b);p[1]-=z['s']
  leaves.clear()
  dep=max(dep,positive([t*8**j/comb(N,j) for j,t in enumerate(p)]))
  if c==4 and path=="best0.91.json":
   assert -6*identity/lower>F(3147,10**6)
   ratio=-2*lower/min(leaves)
   print('tail ratio',float(ratio))
   assert ratio*20000<2**36
 print(path,d,g,N,dep,'PASS',flush=True)
if __name__=='__main__':
 import sys
 for path in sys.argv[1:] or sorted(glob.glob('cert*.json')+glob.glob('mean*.json')):test(path)
