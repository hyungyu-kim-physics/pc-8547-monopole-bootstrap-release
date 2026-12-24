"""Alternative finite-jet primal check by exact rational powers, Fourier jets and rounded radical sums."""
import json,sys
from pathlib import Path
for p in [Path('../../prior/base'),Path('base'),Path('.')]:
 if (p/'independent.py').is_file():
  sys.path.insert(0,str(p.resolve()));break
from independent import jet,ix,col,source,spins
from math import comb,isqrt
import independent
from flint import fmpq as F, fmpz_mat as Z,fmpq_mat as V
from fractions import Fraction
from functools import lru_cache
def fq(x):
 a=Fraction(x)
 return F(a.numerator,a.denominator)
@lru_cache(None)
def radial(l,x,t):
 P=[{l:F(1)}]
 for h in range(1,t//2+1):
  def gap(h,j):return 2*h*(2*x+2*h-3)+(j-l)*(j+l+1)
  p={j:F(0) for j in spins(l,2*h)}
  for m in range(max(h-3,0),h):
   r=h-m;e=x+2*m
   for j,f in P[m].items():
    g=gap(m,j)
    if r==3:p[j]+=f*(6*e+g);continue
    s=1 if r==1 else -1;z=(2 if s==1 else 4)*e+g
    p[j]+=s*f*z
    for u,a,b in source(j):p[u]+=s*f*(2*z*a-4*b)
  for j in p:
   assert gap(h,j)>0
   p[j]/=gap(h,j)
   assert p[j]>=0
  P.append(p)
 return P
def choose(s):
 B=[];ind=[]
 for k in range(9):
  v=[F(12)*(int(i==k)-s*col(6,i//3)[k//3]*col(2,i%3)[k%3]) for i in range(9)]
  for j,u in B:
   v=[x-v[j]*y for x,y in zip(v,u)]
  if any(v):
   j=next(i for i,x in enumerate(v) if x)
   B.append((j,[x/v[j] for x in v]));ind.append(k)
 return ind
@lru_cache(None)
def compute(l,x,t,N):
  U=radial(l,x,t if x else 0)
  keys=ix(N)
  q=[];z=[]
  U2=[[sum((j*j+j)**k*f for j,f in row.items()) for k in range(N//2+1)] for row in U]
  for n,k in keys:
   a=b=0;u,v=1,0
   for i,row in enumerate(U):
    h=(x+2*i)**n*U2[i][k]*2**(n//2)
    a+=u*h;b+=v*h
    u,v=17*u-24*v,17*v-12*u
   if n%2:a,b=2*b,a
   q.append(a);z.append(b)
  return V([q,z]).transpose()
def action(r):
 N=r['N'];d=fq(r['d'])
 t=56;assert N in [9,11,13,15] and d>=F(1,2)
 independent.F=F;J=jet(N);keys=ix(N)
 @lru_cache(None)
 def pref(n,k):
  x=F(1)
  for i in range(k):x*=(d+i)/(i+1)
  for i in range(n):x*=-(2*d+2*k+i)/(i+1)
  return x
 B=[[sum(pref(n-i,k-j)*u[h] for (i,j),u in zip(keys,J) if i<=n and j<=k)/J[0][0] for h in range(len(keys))] for n,k in keys]
 piv={s:choose(s) for s in [-1,1]}
 L=10**175;H=isqrt(2*L**2)
 for typ,c,l,x,w in r['atoms']+[['p',0,0,'0','12']]:
  x,w=fq(x),fq(w)
  assert typ=='p' and w>0 and l>=0 and c in range(9)
  assert l%2==((c%3==2)^(c//3==2))
  if x:assert x>F(1,2) and x>=(l+1 if l else 3 if c==4 else F(1,2))
  else:assert c==l==0 and w==12
  U=radial(l,x,t if x else 0)
  if x:
   k=29
   assert (17-F(3,100))**2<288
   theta=F(3,100)*(F(k+2,k+1)+3*x/(2*k*(k+1)))*(1+F(2,1)/(1+x+2*k))**N
   assert theta<F(1,2)
   mass=sum((x+2*i)*sum(v.values()) for i,v in enumerate(U))
   norm=max(sum(abs(a)*2**n for a,(n,h) in zip(row,keys)) for row in B)
   cost=norm*w*F(3,100)**k*(1+x+2*k)**N*3*mass/(k*(k-1))*100
   bound.append(F((cost*10**100).ceil(),10**100))
  row=[]
  AB=(V(B)*compute(l,x,t,N)*w).tolist()
  for (n,k),(a,b) in zip(keys,AB):
   s=(-1)**n
   for i in piv[s]:
    u=12*((i==c)-s*col(6,c//3)[i//3]*col(2,c%3)[i%3])
    assert abs(u)<=100
    h=10**60*u*(a+b*F(H,L))
    row.append(h.floor())
    assert abs(b*u)*10**60<L
  yield row
for path in sys.argv[1:]:
 r=json.load(open(path))
 P=r['P'];N=r['N'];n=(N//2+1)*(N//2+2)*9//2
 assert len(r['atoms'])==len(P)==n and all(fq(a[3])>0 for a in r['atoms'])
 bound=[];cols=list(action(r));Q=10**130
 PB=Z(P)*Z(cols).transpose()
 assert PB.ncols()==n+1
 for i,row in enumerate(P):
  assert len(row)==n and all(type(x)==int for x in row)
  x= [PB[i,k] for k in range(n+1)]
  e=sum(abs(v-Q*int(j==i)) for j,v in enumerate(x[:-1]))+2*n*sum(map(abs,row))
  z=abs(sum(x))+2*(n+1)*sum(map(abs,row))
  assert F(e+z,Q)+2*sum(bound)*sum(map(abs,row))/10**70<1
 print('PASS full primal alternate',r['d'],N,float(sum(bound)))
