"""Finite Casimir-Bellman demonstration in Q[sqrt(2)] on R4 data. Run with R4 directory as argument."""
from fractions import Fraction as F
from itertools import combinations
from functools import lru_cache
from pathlib import Path
import sys,json,csv
folder=Path(sys.argv[1] if len(sys.argv)>1 else '../base').resolve()
sys.path.insert(0,str(folder))
from exact import family,idx,weights
r=json.loads((folder/'cert9_10_1.0.json').read_text())
I=idx(9,4)
def add(a,b):return a[0]+b[0],a[1]+b[1]
def scale(a,b):return a[0]*b,a[1]*b
def mul(a,b):return a[0]*b[0]+2*a[1]*b[1],a[0]*b[1]+a[1]*b[0]
def sign(a):
 x,y=a
 if x<0:return -sign((-x,-y))
 if y<0:return int(x*x>2*y*y)-int(x*x<2*y*y)
 return int(x+y>0)
def sub(a,b):return add(a,scale(b,-1))
def mini(L):
 v=L[0]
 for x in L[1:]:
  if sign(sub(x,v))<0:v=x
 return v
def test(c,l,D,W):
 T=5
 R,_=family(l,D,2*T)
 def E(k):return D+2*k
 def J(j):return j*(j+1)
 def support(k):return range(max(l%2,l-2*k),l+2*k+1,2)
 def gap(k,j):return 2*k*(2*D+2*k-3)+J(j)-J(l)
 @lru_cache(None)
 def p(k,j):
  a=[0,0]
  for w,(n,h) in zip(W,I):
   a[n%2]+=w*E(k)**n*2**(n//2)*J(j)**h
  for _ in range(k):a=mul(a,(17,-12))
  return tuple(a)
 prefix=(0,0);S=0;full=[];cum=[];means={};moms=[]
 for k,V in enumerate(R):
  assert all(v>=0 for v in V.values())
  if k:
   assert sum(gap(k,j)*v for j,v in V.items())==6*S
   z=sum(32*(k-h)**2*E(h)*b+(16*(k-h)+6*E(h))*m for h,(b,m) in enumerate(moms))
   assert z==sum(gap(k,j)*J(j)*v for j,v in V.items())
   means[k]=z/(6*S)
  moms.append((sum(V.values()),sum(J(j)*v for j,v in V.items())))
  for j,v in V.items():prefix=add(prefix,scale(p(k,j),v))
  S+=E(k)*sum(V.values())
  full.append(prefix);cum.append(S)
 tail=(0,0)
 sharp3=tail;best3=[];sharper=tail;best=[];good=[];raw=[];nonneg=True;loss=[]
 for k in range(5,-1,-1):
  bound=add(full[k],scale(tail,cum[k]))
  # compare to actual through cutoff 10
  assert sign(sub(full[5],bound))>=0
  tight=add(full[k],scale(sharper,cum[k]))
  assert sign(sub(tight,bound))>=0 and sign(sub(full[5],tight))>=0
  tighter=add(full[k],scale(sharp3,cum[k]))
  assert sign(sub(tighter,tight))>=0 and sign(sub(full[5],tighter))>=0
  if sign(tighter)>0:best3.append(2*k)
  if sign(tight)>0:best.append(2*k)
  if sign(bound)>0:good.append(2*k)
  if nonneg and sign(full[k])>0:raw.append(2*k)
  if k:
   nonneg=nonneg and all(sign(p(k,j))>=0 for j in support(k))
   V={J(j):add(tail,scale(add(p(k,j),scale(tail,E(k))),F(6)/gap(k,j))) for j in support(k)}
   tail=mini(list(V.values()))
   t=means[k]
   C=[V[t]] if t in V else []
   for x in V:
    if x<t:
     for y in V:
      if y>t:C.append(add(scale(V[x],(y-t)/(y-x)),scale(V[y],(t-x)/(y-x))))
   sharper=mini(C)
   # Rank three moment from the first two lower moments and angular recurrence
   h=sum(gap(k,j)*J(j)**2*w for j,w in R[k].items())/(6*cum[k-1])
   if len(V)<3:sharp3=sharper
   else:
    C3=[]
    for x,y,z in combinations(V,3):
     def bary(i,j,u):return (h-(j+u)*t+j*u)/((i-j)*(i-u))
     w=bary(x,y,z);u=bary(y,x,z);v=bary(z,x,y)
     if min(w,u,v)>=0:C3.append(add(add(scale(V[x],w),scale(V[y],u)),scale(V[z],v)))
    sharp3=mini(C3)
 assert good and raw and min(good)<=min(raw)
 return min(raw),min(good),min(best),min(best3)
if __name__=='__main__':
 out=csv.writer(sys.stdout);out.writerow(('channel','spin','dimension','raw_cutoff','bellman_cutoff','chord_cutoff','triple_cutoff'))
 for c in range(9):
  W=weights(r,c)[0];odd=(c//3==2)^(c%3==2)
  for l in range(odd,8,2):
   d=F(l+1) if l else F(3) if c==4 else F(50001,100000)
   for h in [F(0),F(1,20),F(1,2),F(1),F(2),F(4),F(8)]:
    out.writerow((c,l,str(d+h),*test(c,l,d+h,W)))
