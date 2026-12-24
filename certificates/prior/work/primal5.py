"""Exact existence in finite partial-multiplet relaxation. Optional numpy --make for discovery."""
import sys,json
from pathlib import Path
for p in [Path('../base'),Path('base'),Path('.')]:
 if (p/'exact.py').is_file():
  sys.path.insert(0,str(p.resolve()));break
from exact import Q,family,basis,idx
from math import isqrt,comb
def K(n):
 return [[Q(1,n),Q(n+1,2)-Q(1,n),Q(n-1,2)],[Q(1,n),Q(1,2)-Q(1,n),Q(-1,2)],[Q(1,n),-Q(1,2)-Q(1,n),Q(1,2)]]
def pivot(s):
 P=[[int(12*((i==j)-s*K(6)[i//3][j//3]*K(2)[i%3][j%3])) for j in range(9)] for i in range(9)]
 W={};R=[]
 for p in P:
  v=p[:]
  for i,w in W.items():v=[x*w[i]-y*v[i] for x,y in zip(v,w)]
  if any(v):
   i=next(i for i,x in enumerate(v) if x);W[i]=v;R.append(p)
 assert len(R)==(4 if s==1 else 5)
 return R
A=10**36;H=10**100;S=isqrt(2*H*H);I=10**48
def cols(r):
 N=r['N'];T=r['T'];d=Q(r['d']);keys=idx(N,N//2)
 assert N%2==1 and T%2==0 and d>=Q(1,2)
 C={s:pivot(s) for s in (1,-1)}
 pref={}
 for n,k in keys:
  pref[n,k]=Q(1) if not n+k else -(2*d+2*k+n-1)*pref[n-1,k]/n if n else (d+k-1)*pref[n,k-1]/k
 U=basis(N,N//2)
 M=[[sum(pref.get((m-n,h-k),0)*row[i] for (n,k),row in zip(keys,U))/U[0][0] for i in range(len(keys))] for m,h in keys]
 for typ,c,j,f,wt in r['atoms']+[['i',0,0,'0','12']]:
  D=Q(f); weight=Q(wt);odd=(c//3==2)^(c%3==2)
  assert weight>0 and j%2==odd and j>=0 and 0<=c<9
  B=2 if odd else 3 if c==4 else Q(1,2)
  if typ=='i':
   assert D==j==c==0 and weight==12
  elif typ=='p':
   assert D>=B and (D>=j+1 if j else D>Q(1,2))
  elif typ=='t':assert D>=B+T+2 and D>=j+(1 if odd or c==4 else Q(1,2))
  else:raise ValueError()
  V=family(j,D,T)[0] if typ=='p' else [{j:Q(1)}]
  assert all(w>=0 for v in V for w in v.values())
  R=[]
  for n,k in keys:
   a=b=Q(0)
   for h in range(len(V)-1,-1,-1):
    u=(D+2*h)**n*sum(w*(l*(l+1))**k for l,w in V[h].items())
    a,b=17*a-24*b+u,17*b-12*a
   if n%2:a,b=2*b,a
   R.append((weight*2**(n//2)*a,weight*2**(n//2)*b))
  row=[]
  for (n,k),m in zip(keys,M):
   x=sum(a*t for (a,b),t in zip(R,m) if t)
   y=sum(b*t for (a,b),t in zip(R,m) if t)
   for p in C[(-1)**n]:
    z=round(A*p[c]*(x+y*Q(S,H)))
    assert 2*abs(A*p[c]*y)<=H
    row.append(z)
  yield row
def verify(r,create=False):
 assert (r["N"],r["T"],Q(r["d"]))==(9,16,Q(53019,50000))
 assert len(r["atoms"])==135 and all(v[0]=="p" and Q(v[3])>0 for v in r["atoms"])
 assert all(v[0] in ('p','t') for v in r['atoms'])
 M=list(zip(*cols(r)));n=len(M)
 assert len(r['atoms'])==n
 if create:
  import numpy as np
  Y=np.array(M,float)[:,:n]/A
  r['P']=[[round(x*I) for x in row] for row in np.linalg.inv(Y)]
 P=r['P'];assert len(P)==n
 err=res=0;G=A*I;B=list(zip(*M));v=list(map(sum,M))
 for i,row in enumerate(P):
  assert len(row)==n and all(type(x)==int for x in row)
  h=sum(map(abs,row))
  err=max(err,sum(abs(sum(x*y for x,y in zip(row,col))-(G if j==i else 0)) for j,col in enumerate(B[:-1]))+n*h)
  res=max(res,abs(sum(x*y for x,y in zip(row,v)))+(n+1)*h)
 print('rank',n,'error',err/G,'residual',res/G,flush=True)
 assert 10**12*err < 265000*G and 10**12*res < 1220*G and err+res<G
if __name__=='__main__':
 if sys.argv[1]=='--make':
  f=sys.argv[2];a=json.load(open(f));p=f.split('_')
  r=dict(N=int(p[1]),T=int(p[4]),d=str(a['d']),atoms=[[t,c,j,str(round(f,5)),str(w)] for (t,c,j,f),x,w,u in a['active']])
  verify(r,True);json.dump(r,open(sys.argv[3],'w'))
 else:verify(json.load(open(sys.argv[1])))
