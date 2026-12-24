import rays as R
import json,sys
from fractions import Fraction as F
from math import comb,lcm
def bern(V):
 # interpolation at n+1 equidistant nodes by Newton differences
 n=len(V)-1
 P=[0]*(n+1);b=[F(1)]
 for k in range(n+1):
  for i,t in enumerate(b):P[i]+=V[0]*t
  V=[y-x for x,y in zip(V,V[1:])]
  b=[(n*x-k*y)/(k+1) for x,y in zip([0]+b,b+[0])]
 return [sum(P[j]*F(comb(i,j),comb(n,j)) for j in range(i+1)) for i in range(n+1)]
def run(p,q):
 a=json.load(open(p));b=json.load(open(q));n=a['N']+1
 assert n==b['N']+1
 A=[]
 for i in [0,n,n//2]+[i for i in range(1,n) if i!=n//2]:
  d=F(a['d'])+(F(b['d'])-F(a['d']))*i/n
  V=[[x*(n-i)+y*i for x,y in zip(u,v)] for u,v in zip(a['V'],b['V'])]
  mat=dict(R.rays(dict(V=V,N=n-1),d))
  for k,w in mat.items():
   try:R.prove(w)
   except ValueError:print('reject',i,d,k);return
  A.append((i,mat));print(i,d,'nodes',flush=True)
 A=[z for i,z in sorted(A)]
 for k in A[0]:
  P=[bern(y) for y in zip(*(a[k] for a in A))]
  for w in zip(*P):R.prove(w)
 print('interval PASS',p,q)
if __name__=='__main__':run(*sys.argv[1:])
