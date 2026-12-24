"""Alternative finite-jet primal check by exact rational powers, Fourier jets and rounded radical sums."""
import json,sys
from pathlib import Path
for p in [Path('../base'),Path('base'),Path('.')]:
 if (p/'independent.py').is_file():
  sys.path.insert(0,str(p.resolve()));break
from independent import F,jet,ix,col,source,spins
from math import comb,isqrt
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
def action(r):
 N=r['N'];t=r['T'];d=F(r['d'])
 t=44;assert N==9 and d>=F(1,2)
 Z=jet(N);keys=ix(N)
 def pref(n,k):
  x=F(1)
  for i in range(k):x*=(d+i)/(i+1)
  for i in range(n):x*=-(2*d+2*k+i)/(i+1)
  return x
 B=[[sum(pref(n-i,k-j)*u[h] for (i,j),u in zip(keys,Z) if i<=n and j<=k)/Z[0][0] for h in range(len(keys))] for n,k in keys]
 piv={s:choose(s) for s in [-1,1]}
 L=10**148;H=isqrt(2*L**2)
 for typ,c,l,x,w in r['atoms']+[['p',0,0,'0','12']]:
  x,w=F(x),F(w)
  assert typ=='p' and w>0 and l>=0 and c in range(9)
  assert l%2==((c%3==2)^(c//3==2))
  if x:assert x>F(1,2) and x>=(l+1 if l else 3 if c==4 else F(1,2))
  else:assert c==l==0 and w==12
  U=radial(l,x,t if x else 0)
  if x:
   k=23
   assert (17-F(3,100))**2<288
   theta=F(3,100)*(F(k+2,k+1)+3*x/(2*k*(k+1)))*(1+F(2,1)/(1+x+2*k))**9
   assert theta<F(1,2)
   mass=sum((x+2*i)*sum(v.values()) for i,v in enumerate(U))
   norm=max(sum(abs(a)*2**n for a,(n,h) in zip(row,keys)) for row in B)
   bound.append(norm*w*F(3,100)**k*(1+x+2*k)**9*3*mass/(k*(k-1))*100)
  q=[];z=[]
  for n,k in keys:
   a=b=0;u,v=1,0
   for i,row in enumerate(U):
    h=w*(x+2*i)**n*sum((j*j+j)**k*f for j,f in row.items())*2**(n//2)
    a+=u*h;b+=v*h
    u,v=17*u-24*v,17*v-12*u
   if n%2:a,b=2*b,a
   q.append(a);z.append(b)
  row=[]
  for (n,k),m in zip(keys,B):
   a=sum(i*j for i,j in zip(m,q) if i);b=sum(i*j for i,j in zip(m,z) if i)
   s=(-1)**n
   for i in piv[s]:
    u=12*((i==c)-s*col(6,c//3)[i//3]*col(2,c%3)[i%3])
    assert abs(u)<=100
    h=10**40*u*(a+b*F(H,L))
    row.append(h.numerator//h.denominator)
    assert abs(b*u)*10**40<L
  yield row
r=json.load(open(sys.argv[1]));P=r['P']
assert len(r['atoms'])==len(P)==135 and all(F(a[3])>0 for a in r['atoms'])
bound=[];cols=list(action(r));Q=10**88
for i,row in enumerate(P):
 assert len(row)==135 and all(type(x)==int for x in row)
 x=[sum(a*b for a,b in zip(row,col)) for col in cols]
 e=sum(abs(v-Q*int(j==i)) for j,v in enumerate(x[:-1]))+270*sum(map(abs,row))
 z=abs(sum(x))+272*sum(map(abs,row))
 assert F(e+z,Q)+2*sum(bound)*sum(map(abs,row))/10**48<1
print('PASS full primal alternate',r['d'],float(sum(bound)))
