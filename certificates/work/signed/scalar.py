"""Exact signed crossing certificate. Numeric optimizer is optional."""
from pathlib import Path
import sys,json
from math import comb
from fractions import Fraction as F
sys.path.insert(0,str(Path('../../prior/work').resolve()))
from exact import basis,idx
def pairs(N,d):
 I=idx(N,N//2);B=basis(N,N//2)
 P={}
 for n,k in I:
  P[n,k]=-(2*d+2*k+n-1)*P[n-1,k]/n if n else (d+k-1)*P[n,k-1]/k if k else F(1)
 W=[[sum(P.get((n-a,k-b),0)*r[i] for r,(a,b) in zip(B,I))/B[0][0] for i in range(len(I))] for n,k in I if n%2]
 return I,W
def solve(N,d,g,z,ng=4,u=2):
 import numpy as np,scipy.optimize as so
 I,W=pairs(N,d);W=np.array(W,float)
 edge=g+4
 cells=[]
 for l,b in [(0,g),(2,F(3)),(4,F(5))]:
  while b<edge:
   e=min(edge,b+F(1,ng));cells.append((l,b,e));b=e
 M=len(W)+len(cells);R=[]
 def put(x,t=None,h=0):
  row=np.zeros(M);row[:len(W)]=x
  if t!=None:row[len(W)+t]=float(h)
  R.append(row)
 def point(E,J):return W@np.array([(2**.5*float(E))**n*J**k for n,k in I])
 put(point(0,0));put(-point(z,u*(u+1)))
 # spin Bernstein and E translation
 for m in range(N+1):
  for a in range(N//2+1):
   col=[]
   for n,k in I:
    r=sum(comb(n+k,i)*comb(k,m-i)*edge**(n+k-i)*(edge-1)**(k-m+i) for i in range(max(0,m-k),min(n+k,m)+1))
    col.append(float(r)*2**(n/2)*comb(a,k)/comb(N//2,k))
   put(W@np.array(col))
 for t,(l,b,e) in enumerate(cells):
  for m in range(N+1):
   def bb(D,n):return sum(comb(n,i)*D**(n-i)*(e-b)**i/comb(N,i)*comb(m,i) for i in range(min(n,m)+1))
   def local(D,j):return W@np.array([2**(n/2)*float(bb(D,n))*(j*(j+1))**k for n,k in I])
   x=b+(e-b)*m/N
   put(local(b,l),t,6*x)
   for j in range(max(l-2,0),l+3,2):put((17-12*2**.5)*local(b+2,j),t,-(4*x-2+j*(j+1)-l*(l+1)))
 A=np.array(R);A/=np.linalg.norm(A,axis=1)[:,None]
 r=so.linprog(np.r_[np.zeros(M),-1],np.c_[-A,np.ones(len(R))],np.zeros(len(R)),bounds=(-1,1))
 if r.success and -r.fun>1.e-10:
  print('SUCCESS',N,d,g,z,u,ng,-r.fun,len(R),flush=True)
  f=dict(N=N,d=str(d),g=str(g),z=str(z),u=u,ng=ng,V=[round(v*10**13) for v in r.x[:-1]])
  return f
 else:print('failed',N,d,g,z,u,ng,r.fun,flush=True)
if __name__=='__main__':
 for N in [5,7,9]:
  for g in [F(2),F(7,4),F(5,2),F(3)]:
   for u in [2,0]:
    v=solve(N,F(13,25),g,g+2,2,u)
    if v:json.dump(v,open('scalar.json','w'));sys.exit()
