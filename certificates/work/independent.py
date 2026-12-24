"""Cross-check via tensor Fourier moments, cardinal interpolation and exact quadratic signs."""
from fractions import Fraction as F
from functools import lru_cache as cache
from math import comb,lcm,factorial
import sys,json
def integral(A):
 m=lcm(*(v.denominator for row in A for v in row))
 return [[int(v*m) for v in row] for row in A]
def product(A,B):
 cols=list(zip(*B))
 return [[sum(i*j for i,j in zip(row,col)) for col in cols] for row in A]
def times(a,b):
 v=[0]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):v[i+j]+=x*y
 return v
def interp(grid):
 B=[]
 for x in grid:
  v=[F(1)]
  for y in grid:
   if y!=x:v=times(v,[F(-y,x-y),F(1,x-y)])
  B.append(v)
 return B
def ix(N):return [(n-2*k,k) for k in range(N//2+1) for n in range(2*k,N+1)]
@cache(None)
def jet(N):
 # f_n(a) at one rho coordinate with a=X+sqrt(2)m
 f=[[F(1)]]
 for n in range(N):
  t=[F(0)]*(n+2)
  for k in range(n+1):
   for i,v in enumerate(f[n-k]):t[i+1]+=v*F(comb(2*k,k),2*4**k)
  for i,v in enumerate(f[n]):t[i]-=n*v
  f.append([v/(n+1) for v in t])
 def b(p,q,k):
  return sum((-1)**h*comb(q,h)*comb(p,k-h) for h in range(k+1))
 I=ix(N);Z=[[F(0)]*len(I) for i in I]
 for r,(n,k) in enumerate(I):
  for a in range(n+2*k+1):
   h=n+2*k-a;z=b(a,h,2*k)
   for p,v in enumerate(f[a]):
    for q,w in enumerate(f[h]):
     if v*w:
      for s in range((p+q)//2+1):
       Z[r][I.index((p+q-2*s,s))]+=z*v*w*b(p,q,2*s)*2**s
 # Fourier moments have degree s in J by Legendre's ODE
 H=[[F(0)]*len(I) for i in I]
 for r,(n,k) in enumerate(I):
  for j,v in enumerate(interp([j*(j+1) for j in range(k+1)])):
   m=sum(F(comb(2*p,p)*comb(2*j-2*p,j-p),4**j)*(2*p-j)**(2*k) for p in range(j+1))
   for u,t in enumerate(v):H[r][I.index((n,u))]+=m*t
 return integral(product(Z,H))
def col(n,i):
 x,y,z=[[F(1,n),0,0],[-F(1,n),F(1,2),F(1,2)],[0,F(-1,2),F(1,2)]][i]
 return (n*z+y+x,y+x,x-y)
@cache(None)
def external(N,d,D,g):
 I=ix(N);A=[]
 for t in range(g+1):
  a=d+t*(D-d)
  B={}
  for n,k in I:
   if n:B[n,k]=-B[n-1,k]*(2*a+2*k+n-1)/n
   elif k:B[n,k]=B[n,k-1]*(a+k-1)/k
   else:B[n,k]=F(1)
  A.append([B.get((n-i,k-j),0) for n,k in I for i,j in I])
 # interpolate raw external factors separately, keep global multiplier
 return integral(A)
def rows(r,c):
 N=r['N'];I=ix(N);v=[r['V']]+r['transport'];g=N+len(v)-1
 a=col(6,c//3);b=col(2,c%3)
 W=integral([[row[c]-(-1)**n*sum(x*a[i//3]*b[i%3] for i,x in enumerate(row)) for row,(n,k) in zip(A,I)] for A in v])
 d=F(r['d']);D=F(r['D']);A=[]
 for t,B in enumerate(external(N,d,D,g)):
  w=[sum(x*t**j for j,x in enumerate(u)) for u in zip(*W)]
  A.append([sum(x*y for x,y in zip(w,B[h::len(I)])) for h in range(len(I))])
 basis=integral([[F(comb(i,k),comb(g,k)) for k in range(g+1)] for i in range(g+1)])
 return product(product(basis,product(integral(list(zip(*interp(range(g+1))))),A)),jet(N))
def positive(a,b):
 return a>=0 and (b>=0 and a+b>0 or b<0 and a*a>2*b*b) or a<0 and b>0 and 2*b*b>a*a
def prove(v,h=0):
 if all(positive(*x) for x in v):return
 assert h<18 and positive(*v[0]) and positive(*v[-1])
 def half(v):
  n=len(v)-1
  return [(sum(comb(i,j)*v[j][0] for j in range(i+1))<<(n-i),sum(comb(i,j)*v[j][1] for j in range(i+1))<<(n-i)) for i in range(n+1)]
 prove(half(v),h+1);prove(half(v[::-1]),h+1)
@cache(None)
def rays(N,l,start):
 # powers of E=lb+v (X=lambda E), homogeneous variable v/ (1+v)
 L=N//2;lam=F(14142135,10**7);R=[]
 for n,k in ix(N):
  A=[]
  for s in range(L+1 if l>=T+6 else 1):
   p=[F(0)]*(N+1)
   for u in range(k+1):
    q=F(comb(s,u)*comb(k,u),comb(L,u))*(l*l+l)**(k-u)
    for i in range(n+1):
     for h in range(u+1):
      p[i+u+h]+=q*comb(n,i)*lam**n*start**(n-i)*comb(u,h)*(2*l+1)**(u-h)
   A.extend(x*8**i/comb(N,i) for i,x in enumerate(p))
  R.append(A)
 return integral(R)
def spins(l,n):return range(max(l-n,l%2),l+n+1,2)
@cache(None)
def source(j):
 # A and B via multiplying Legendre polynomials by eta
 def eta(j):return [(j+1,F(j+1,2*j+1)),(j-1,F(j,2*j+1))]
 a={j:-1};b={}
 for t,x in eta(j):
  if x:
   for u,y in eta(t):
    if y:a[u]=a.get(u,0)+2*x*y
 for t,v in a.items():b[t]=-j*(v+(t==j))
 if j:
  for u,x in eta(j-1):
   if x:b[u]+=2*j*x
 return [(t,v,b[t]) for t,v in a.items()]
def levels(l,x):
 D=1;P=[{l:F(1)}]
 for h in range(1,T//2+1):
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
   D*=gap(h,j);p[j]/=gap(h,j)
  P.append(p)
 return P,D
@cache(None)
def vals(l,N):
 g=N+sum(len(spins(l,i)) for i in range(2,T+1,2))
 data=[]
 for x in range(l+3,l+g+4):
  H,D=levels(l,x);R=[]
  S=[[D*sum(v*(j*j+j)**k for j,v in p.items()) for k in range(N//2+1)] for p in H]
  for n,k in ix(N):
   a=b=0
   for i in range(T//2,-1,-1):
    a,b=17*a-24*b+S[i][k]*(x+2*i)**n,17*b-12*a
   if n%2:a,b=2*b,a
   R.extend((a*2**(n//2),b*2**(n//2)))
  data.append(R)
 return integral(data)
@cache(None)
def primary(l,N,start,end):
 A=vals(l,N);g=len(A)-1
 # direct Lagrange polynomial in homogeneous coordinates
 U=[]
 for i in range(g+1):
  v=[F((-1)**(g-i)*comb(g,i))]
  for j in range(g+1):
   if j!=i:v=times(v,[start-l-3-j,end-l-3-j])
  U.append([x/comb(g,k) for k,x in enumerate(v)])
 return product(list(zip(*A)),integral(U))
def check(r):
 N=r['N'];assert N in range(9,30,2) and r["T"]==T and r['L']==N//2
 for c in range(9):
  W=rows(r,c);odd=(c//3==2)^(c%3==2)
  if c==0:assert min(v[0] for v in W)>0
  e=T+(4 if odd else 5 if c==4 else F(5,2))
  for l in range(int(odd),T+8,2):
   b=max(e,l+1 if odd or c==4 else l+F(1,2))
   for u in product(W,rays(N,l,b)):
    for i in range(0,len(u),N+1):prove([(x,0) for x in u[i:i+N+1]])
   t=l+1 if l else 3 if c==4 else F(1,2)
   if t<e:
    A=primary(l,N,t,e)
    for a,b in zip(product(W,A[::2]),product(W,A[1::2])):prove(list(zip(a,b)))
  print(c,flush=True)
if __name__=='__main__':
 for f in sys.argv[1:]:
  print(f,flush=True);r=json.load(open(f));T=r["T"];assert T in range(10,34,2);rays.cache_clear();primary.cache_clear();vals.cache_clear();check(r);print('PASS',flush=True)
