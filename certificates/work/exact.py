"""Verify a polynomial path in d using integer rectangle positivity."""
import json,sys
from fractions import Fraction as Q
from math import comb,lcm
from functools import lru_cache
def clear(A):
 l=lcm(*(v.denominator for p in A for v in p))
 return [[int(x*l) for x in p] for p in A]
def pos(a,k=0):
 if min(a)>0:return k
 if min(a[0],a[-1])<=0 or k>25:raise ValueError(k)
 L=[];R=[]
 while a:
  L.append(a[0]<<(len(a)-1));R.append(a[-1]<<(len(a)-1))
  a=[x+y for x,y in zip(a,a[1:])]
 return max(pos(L,k+1),pos(R[::-1],k+1))
from math import factorial
from collections import defaultdict
def mm(A,B):
 C=list(zip(*B))
 return [[sum(x*y for x,y in zip(a,b) if x and y) for b in C] for a in A]
def idx(N,L):return [(n,k) for k in range(L+1) for n in range(N+1-2*k)]
@lru_cache(None)
def basis(N,L):
 def mul(a,b):
  c=defaultdict(Q)
  for (i,j,k,h),v in a.items():
   for (u,w,r,s),t in b.items():
    if i+j+u+w<=N and j+w<=2*L:c[i+u,j+w,k+r,h+s]+=v*t
  return c
 e={(0,0,0,0):Q(1)}
 c=[Q(1)]
 for i in range(1,N):c.append(Q(comb(2*i,i),4**i)-c[-1])
 def log(s):return {(n-k,k,1-s,0):comb(n,k)*c[n-1]/n for n in range(1,N+1) for k in range(s,min(2*L,n)+1,2)}
 A=log(0);B=log(1);B=mul(B,B);F=defaultdict(Q,e);H=defaultdict(Q)
 for x,h,g in [(A,F,0),(B,H,1)]:
  p=e
  for i in range(1,(L if g else N)+1):
   p=mul(p,x)
   for t,v in p.items():h[t]+=v*2**(i*g)/factorial(i+i*g)
 p=e;G=defaultdict(Q,e)
 for i in range(1,L+1):
  p=mul(mul(p,H),{(0,0,0,1):Q(1,2*i*i),(0,0,0,0):Q(1-i,2*i)})
  for t,v in p.items():G[t]+=v
 R=mul(F,G);I=idx(N,L)
 return clear([[R[n,2*k,u,w] for u,w in I] for n,k in I])
def weights(r,channel):
 def K(n):return [[Q(1,n),Q(n+1,2)-Q(1,n),Q(n-1,2)],[Q(1,n),Q(1,2)-Q(1,n),Q(-1,2)],[Q(1,n),-Q(1,2)-Q(1,n),Q(1,2)]]
 N=r['N'];d=Q(r['d']);delta=Q(r.get('D',r['d']))-d
 c=[int(12*K(6)[i//3][channel//3]*K(2)[i%3][channel%3]) for i in range(9)]
 V=[[12*v[channel]-(-1)**k*sum(x*y for x,y in zip(c,v)) for (k,h),v in zip(idx(N,r['L']),W)] for W in [r['V']]+r.get('transport',[])]
 L=r['L'];I=idx(N,L)
 @lru_cache(None)
 def pref(n,k):
  if n==k==0:return [Q(1)]
  a=pref(n-1,k) if n else pref(0,k-1)
  x,y=(-(2*d+2*k+n-1)/n,-2*delta/n) if n else ((d+k-1)/k,delta/k)
  return [x*i+y*j for i,j in zip(a+[0],[0]+a)]
 deg=N+len(V)-1 if delta else 0
 W=[[Q(0)]*len(I) for _ in range(deg+1)]
 for u,v in enumerate(V):
  for (n,k),x in zip(I,v):
   for j,(m,h) in enumerate(I):
    if m<=n and h<=k:
     for a,b in enumerate(pref(n-m,k-h)):
      if b:W[u+a][j]+=x*b
 B=[[Q(comb(i,k),comb(deg,k)) for k in range(deg+1)] for i in range(deg+1)]
 return mm(clear(mm(B,W)),basis(N,L))
def mul(a,b):
 c=[0]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):c[i+j]+=x*y
 return c
def power(a,n):
 p=[1]
 for _ in range(n):p=mul(p,a)
 return p
@lru_cache(None)
def ray(N,L,j,b,tail):
 H=Q(14142135,10**7);I=idx(N,L);R=[]
 for n,k in I:
  J=j*(j+1);p=[]
  for h in range(k+1):
   v=mul(power([b*H,8],n),power([0,(2*j+1)*8/H,64/H**2],h))
   p.append(v+[0]*(N+1-len(v)))
  R.append([sum(comb(k,h)*J**(k-h)*p[h][i]*Q(comb(l,h),comb(L,h)) for h in range(k+1))/comb(N,i) for l in range(L+1 if tail else 1) for i in range(N+1)])
 return clear(R)
@lru_cache(None)
def ops(j):
 a=Q(2*j*(j-1),4*j*j-1);b=Q(1,(2*j+3)*(2*j-1));c=Q(2*(j+1)*(j+2),(2*j+3)*(2*j+1))
 return [(j-2,a,(j+1)*a),(j,b,2*j*(j+1)*b),(j+2,c,-j*c)]
def family(l,D,T):
 def dc(n,j):return n*(2*D+n-3)+j*(j+1)-l*(l+1)
 den=1;R=[{l:Q(1)}]
 for n in range(2,T+1,2):
  H=defaultdict(Q)
  for k in range(1,min(3,n//2)+1):
   m=n-2*k;E=D+m
   for j,v in R[-k].items():
    w=dc(m,j)
    H[j]+=v*[0,w+2*E,-w-4*E,w+6*E][k]
    if k<3:
     for u,a,b in ops(j):
      if u>=0:H[u]+=v*((2*w+4*E)*a-4*b if k==1 else (-2*w-8*E)*a+4*b)
  row={}
  for j in range(max(l%2,l-n),l+n+1,2):
   den*=dc(n,j);row[j]=H[j]/dc(n,j)
  R.append(row)
 return R,den
@lru_cache(None)
def samples(l,N,L,T):
 I=idx(N,L);deg=N+sum(len(range(max(l%2,l-n),l+n+1,2)) for n in range(2,T+1,2))
 A=[]
 for D in range(l+2,l+3+deg):
  R,den=family(l,D,T)
  row=[[0,0] for _ in I];a,b=1,0
  for h,r in enumerate(R):
   s=[sum(v*(j*(j+1))**k for j,v in r.items())*den for k in range(L+1)]
   for q,(n,k) in enumerate(I):
    t=s[k]*(D+2*h)**n*2**(n//2)
    row[q][0]+=t*(2*b if n%2 else a)
    row[q][1]+=t*(a if n%2 else b)
   a,b=17*a-24*b,17*b-12*a
  A.append([x for v in row for x in v])
 return clear(A)
@lru_cache(None)
def block(l,N,L,T,start,end):
 A=samples(l,N,L,T);deg=len(A)-1;R=[];p=[1]
 while A:
  R.append([v*factorial(deg)//factorial(len(R)) for v in A[0]])
  A=[[y-x for x,y in zip(a,b)] for a,b in zip(A,A[1:])]
 M=[]
 for k in range(deg+1):
  M.append([x/Q(comb(deg,i)) for i,x in enumerate(mul(p,power([1,1],deg-k)))])
  p=mul(p,[start-l-2-k,end-l-2-k])
 return list(zip(*mm(list(zip(*clear(M))),R)))
def test(r):
 N,L,T=r['N'],r['L'],r.get('T',0);cap=T+6 if T else 8
 for c in range(9):
  odd=(c%3==2)^(c//3==2);a=1 if odd or c==4 else Q(1,2)
  edge=T+2+(2 if odd else 3 if c==4 else Q(1,2)) if T else 3 if c==4 else 0
  W=weights(r,c);depth=0
  if c==0:assert min(w[0] for w in W)>0
  for j in range(int(odd),cap+2,2):
   b=max(j+a,edge)
   assert j<cap or b==j+a
   for row in mm(W,ray(N,L,j,b,j>=cap)):
    for i in range(0,len(row),N+1):
     try:depth=max(depth,pos(row[i:i+N+1]))
     except ValueError:print('raw fail',c,j,i,flush=True);raise
   start=j+1 if j else 3 if c==4 else Q(1,2)
   if T and start<edge:
    B=block(j,N,L,T,start,edge)
    for u,v in zip(mm(W,B[::2]),mm(W,B[1::2])):
     try:
      for h in [141421356237309504880168872420969807856967187537694,141421356237309504880168872420969807856967187537695]:
       depth=max(depth,pos([10**50*x+h*y for x,y in zip(u,v)]))
     except ValueError:print('block fail',c,j,flush=True);raise
  print(c,depth,flush=True)
 print('PASS')
if __name__=='__main__':
 for path in sys.argv[1:]:
  print(path,flush=True)
  try:test(json.load(open(path)))
  except ValueError:print('REJECT');sys.exit(1)
