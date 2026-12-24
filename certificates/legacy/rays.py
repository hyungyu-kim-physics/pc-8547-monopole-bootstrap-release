from fractions import Fraction as F
from math import comb
import json,sys
def coeff(n,c):
 # independently permute the three pairings
 a,b,z=[(F(1,n),0,0),(-F(1,n),F(1,2),F(1,2)),(0,-F(1,2),F(1,2))][c]
 return [n*z+a+b,a+b,a-b]
def add(A,B):return [x+y for x,y in zip(A,B)]
def scale(A,b):return [x*b for x in A]
def prove(w,k=0):
 if min(w)>0:return k
 if k>=28 or min(w[0],w[-1])<=0:raise ValueError(('fail',k))
 L=[];R=[]
 while w:
  L.append(w[0]);R.append(w[-1]);w=[(a+b)/2 for a,b in zip(w,w[1:])]
 return max(prove(L,k+1),prove(R[::-1],k+1))
def jets(d,N):
 # scalar series via logarithmic derivative
 z=[F(0)]*(N+1)
 c=[sum((-1)**(k-i)*F(comb(2*i,i),4**i) for i in range(k+1)) for k in range(N+1)]
 f=[[F(1)]+z[1:]]
 for n in range(N):
  q=z
  for k in range(n+1):
   r=f[n-k];q=add(q,add(scale([0]+r[:-1],c[k]),scale(r,-2*d*(-1)**k)))
  f.append(scale(q,F(1,n+1)))
 u=[];v=[]
 for n in range(N-1):
  q=h=z
  for k in range(n+1):
   r=f[n-k]
   q=add(q,add(scale(r,(-1)**k*(k+1)*d),scale([0]+r[:-1],(k+1)*c[k+1]/2)))
   h=add(h,scale(r,sum(c[i]*c[k-i] for i in range(k+1))/2))
  u.append(q);v.append(h)
 return f+u,[z]*(N+1)+v
def polys(r,d):
 N=r['N'];V=r['V'];assert len(V)==2*N and N%2==1
 f,u=jets(d,N)
 for i in range(9):
  c=[x*y for x in coeff(6,i//3) for y in coeff(2,i%3)]
  w=[v[i]-(-1)**k*sum(x*y for x,y in zip(c,v)) for k,v in enumerate(V)]
  yield tuple([sum(x*y for x,y in zip(w,h)) for h in zip(*p)] for p in [f,u])
def rays(r,d):
 N=r['N'];t=F(14142135,10**7)
 for i,(f,h) in enumerate(polys(r,d)):
  if i==0:yield (0,'id'),[f[0]]
  odd=(i%3==2)^(i//3==2)
  for j in range(int(odd),8 if odd else 7,2):
   a=F(1) if odd or i==4 else F(1,2)
   b=t*max(3 if i==4 else 0,j+a)
   if j>=6:
    p=[f[k]+h[k]*a*(a-1)+(h[k-1]*(1-2*a)/t if k else 0)+(h[k-2]/t**2 if k>=2 else 0) for k in range(N+1)]
   else:p=add(f,scale(h,j*(j+1)))
   yield (i,j),[sum(p[l]*comb(l,k)*b**(l-k) for l in range(k,N+1))*8**k/comb(N,k) for k in range(N+1)]
def check(path):
 r=json.load(open(path));dep=0
 for key,v in rays(r,F(r['d'])):
  try:dep=max(dep,prove(v))
  except ValueError:print(path,key,'REJECT');return
 print(path,dep,'PASS')
if __name__=='__main__':
 for file in sys.argv[1:]:check(file)
