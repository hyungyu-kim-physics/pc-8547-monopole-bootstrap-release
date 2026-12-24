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
@lru_cache(None)
def base(d,N,b,j):
 # powers of z=(X-b)/8, y^2 via logarithmic derivative
 H=Q(14142135,10**7);b=b*H
 c=[Q(comb(2*i,i),4**i) for i in range(N+1)]
 f=[[Q(1)]+[Q(0)]*N]
 for n in range(N):
  a=[sum(c[i]*f[n-i][k] for i in range(n+1)) for k in range(N+1)]
  f.append([(b*a[k]+(8*a[k-1] if k else 0)-(2*d+n)*f[n][k])/(n+1) for k in range(N+1)])
 j0,j1=(j,0) if j<6 else (j,8/H)
 J=[j0*(j0+1),j1*(2*j0+1),j1**2]
 # (1+x)^2(1-x) h = [(1-x)d+X(-1+3x)/(4sqrt(1-x))+J/2] f
 s=[]
 for n in range(N-1):
  row=[]
  for k in range(N+1):
   t=d*(f[n][k]-(f[n-1][k] if n else 0))+sum(J[u]*f[n][k-u] for u in range(min(k,2)+1))/2
   t+=sum(((3*c[i-1] if i else 0)-c[i])*(b*f[n-i][k]+(8*f[n-i][k-1] if k else 0)) for i in range(n+1))/4
   row.append(t+sum(s[n-i][k]*v for i,v in [(1,-1),(2,1),(3,1)] if n>=i))
  s.append(row)
 return clear([[v/comb(N,k) for k,v in enumerate(p)] for p in f+s])
def weights(r,channel):
 def K(n):return [[Q(1,n),Q(n+1,2)-Q(1,n),Q(n-1,2)],[Q(1,n),Q(1,2)-Q(1,n),Q(-1,2)],[Q(1,n),-Q(1,2)-Q(1,n),Q(1,2)]]
 N=r['N'];d=Q(r['d']);delta=Q(r.get('D',r['d']))-d
 c=[int(12*K(6)[i//3][channel//3]*K(2)[i%3][channel%3]) for i in range(9)]
 V=[[12*v[channel]-(-1)**k*sum(x*y for x,y in zip(c,v)) for k,v in enumerate(W)] for W in [r['V']]+r.get('transport',[])]
 L=N+len(V)-1
 # (1+x)^(-2 delta t) times [1+delta t y^2/(1+x)^2]
 P=[[Q(1)]]
 for i in range(N):
  P.append([(-2*delta*x-i*y)/(i+1) for x,y in zip([0]+P[-1],P[-1]+[0])])
 H=[[0]+[delta*sum((-1)**(i-h)*(i-h+1)*P[h][k] for h in range(k,i+1)) for k in range(i+1)] for i in range(N-1)]
 W=[[Q(0)]*(2*N) for i in range(L+1)]
 for l,v in enumerate(V):
  for i,p in enumerate(P):
   for k,a in enumerate(p):
    for h in range(N+1-i):W[l+k][h]+=a*v[h+i]
    for h in range(N-1-i):W[l+k][N+1+h]+=a*v[N+1+h+i]
  for i,p in enumerate(H):
   for k,a in enumerate(p):
    for h in range(N-1-i):W[l+k][h]+=a*v[N+1+h+i]
 return clear([[sum(W[k][i]*Q(comb(l,k),comb(L,k)) for k in range(l+1)) for i in range(2*N)] for l in range(L+1)])
def check(path):
 r=json.load(open(path));N=r['N'];d=Q(r['d']);assert N%2
 for i in range(9):
  W=weights(r,i);odd=(i//3==2)^(i%3==2);depth=0
  if i==0:assert min(w[0] for w in W)>0,'identity'
  for j in range(int(odd),8,2):
   b=max(Q(299999,100000) if i==4 and j==0 else 3 if i==4 else 0,j+(1 if odd or i==4 else Q(1,2)))
   A=list(zip(*base(d,N,b,j)))
   for k,w in enumerate(W):
    try:depth=max(depth,pos([sum(x*y for x,y in zip(w,p)) for p in A]))
    except ValueError:print(path,'reject',i,j,k);return False
  print(i,depth,flush=True)
 print(path,'PASS');return True
if __name__=='__main__':
 for p in sys.argv[1:]:assert check(p)
