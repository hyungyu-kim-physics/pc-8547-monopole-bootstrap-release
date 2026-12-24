"""Independent Fourier + interpolation + integer squares."""
from fractions import Fraction as F
from math import comb
from pathlib import Path
import sys,json
sys.path.insert(0,str(Path('../../prior/work').resolve()))
from independent import ix,jet,interp,positive
def verify(f):
 rows=[]
 d=F(f['d']);g=F(f['g']);N=f['N'];L=N//2;v=f['V'];step=F(1,f['ng'])
 I=ix(N);B=jet(N);edge=g+4
 assert F(1,2)<=d and 1<g<=3 and f['z']==str(g+2) and f['u']==0
 W=[F(0)]*len(I);a=0
 def poch(x,n):
  y=1
  for t in range(n):y=y*(x+t)/(t+1)
  return y
 for m,h in I:
  if m%2:
   for i,(n,k) in enumerate(I):
    if n<=m and k<=h:W[i]+=v[a]*poch(d,h-k)*(-1)**(m-n)*poch(2*d+2*(h-k),m-n)
   a+=1
 R=[sum(x*y for x,y in zip(W,b))/B[0][0]*2**(n//2) for b,(n,k) in zip(zip(*B),I)]
 def p(E,J):
  x=[F(0),F(0)]
  for (n,k),r in zip(I,R):x[n%2]+=r*E**n*J**k
  return x
 rows.extend([p(0,0),[-i for i in p(g+2,0)]])
 def inv(X,t):
  m=len(X)-1;Z=interp(list(range(m+1)))
  def value(i,j):
   return sum((Z[j][h]*(m**h)*F(comb(i,h),comb(m,h)) for h in range(i+1)),F(0)) if t else Z[j][i]
  return [[sum(value(i,j)*x[r] for j,x in enumerate(X)) for r in (0,1)] for i in range(m+1)]
 H=[]
 for i in range(N+1):
  x=edge+i
  H.append(inv([p(x,F(j,L)*x*(x-1)) for j in range(L+1)],True))
 for spin in zip(*H):
  rows.extend(inv(spin,False))
 for ell in [0,2,4]:
  lo=g if not ell else F(ell+1)
  while lo<edge:
   hi=min(lo+step,edge);u=v[a];a+=1
   for j in [-1]+list(range(max(ell-2,0),ell+3,2)):
    def row(x):
     if j<0:
      r,s=p(x,ell*(ell+1));return r+6*u*x,s
     r,s=p(x+2,j*(j+1))
     return 17*r-24*s-u*(4*x-2+(j-ell)*(j+ell+1)),17*s-12*r
    rows.extend(inv([row(lo+(hi-lo)*i/N) for i in range(N+1)],True))
   lo=hi
 assert a==len(v)

 return rows,inv
f=json.load(open('high.json'));assert f['N']==7
R=[]
for j in range(8):
 f['d']=str(F(519,1000)+F(2*j,7000))
 a,inv=verify(f);assert len(a)==482
 R.append(a);print('node',j,flush=True)
for c in zip(*R):
 assert all(positive(*u) for u in inv(c,True))
print('PASS alternate interval')
