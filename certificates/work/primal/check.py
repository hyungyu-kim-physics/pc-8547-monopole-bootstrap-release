"""Full-block positive finite jets. Needs python-flint. Supply --make support.json output.json to create."""
import json,sys,time
from pathlib import Path
from fractions import Fraction
from math import isqrt
import flint as f
from flint import fmpq as F,fmpz_mat as Z,fmpq_mat as V
sys.path.insert(0,'../../prior/base')
import exact as g
def q(x):
 a=Fraction(str(x));return F(a.numerator,a.denominator)
def K(n):
 return [[F(1,n),F(n+1,2)-F(1,n),F(n-1,2)],[F(1,n),F(1,2)-F(1,n),F(-1,2)],[F(1,n),-F(1,2)-F(1,n),F(1,2)]]
def pivot(s):
 P=[[12*((i==j)-s*K(6)[i//3][j//3]*K(2)[i%3][j%3]) for j in range(9)] for i in range(9)]
 W={};R=[]
 for p in P:
  v=p[:]
  for i,w in W.items():v=[x*w[i]-y*v[i] for x,y in zip(v,w)]
  if any(v):
   i=next(i for i,x in enumerate(v) if x);W[i]=v;R.append(p)
 assert len(R)==(4 if s==1 else 5)
 assert all(abs(x)<=100 for r in R for x in r)
 return R
def run(r,make):
 N=r['N'];d=q(r['d']);L=N//2;T=56;k=T//2+1
 assert d>=F(1,2) and N in [9,11,13,15,17,19]
 n=(L+1)*(L+2)*9//2
 assert len(r['atoms'])==n
 H=10**170;h=F(isqrt(2*H*H),H); A=10**60;I=10**70
 U=g.basis(N,L);keys=g.idx(N,L);g.Q=F
 C={s:pivot(s) for s in (1,-1)}
 pref={}
 for i,j in keys:
  pref[i,j]=F(1) if not i+j else -(2*d+2*j+i-1)*pref[i-1,j]/i if i else (d+j-1)*pref[i,j-1]/j
 M=V([[pref.get((m-i,l-j),0) for i,j in keys] for m,l in keys])*V(U)/U[0][0]
 norm=max(sum(abs(a)*2**i for a,(i,j) in zip(y,keys)) for y in M.tolist())
 b=F(0);B=[];rho=F(29438,10**6);assert (17-rho)**2<288
 for typ,c,l,x,y in r['atoms']+[['i',0,0,'0','12']]:
  D,w=q(x),q(y)
  assert w>0 and c in range(9) and type(l)==int and l>=0 and l%2==((c%3==2)^(c//3==2))
  assert (typ=='p' and D>F(1,2) and D>=(l+1 if l else 3 if c==4 else 0)) or (typ=='i' and not D and c==l==0 and w==12 and len(B)==n)
  R=g.family(l,D,T if D else 0)[0]
  assert all(t>=0 for v in R for t in v.values())
  if D:
   S=sum((D+2*j)*sum(v.values()) for j,v in enumerate(R))
   th=rho*(F(k+2,k+1)+3*D/(2*k*(k+1)))*(1+2/(1+D+2*k))**N
   assert th<1
   b+=w*3*S*rho**k*(1+D+2*k)**N/(2*k*(k-1)*(1-th))
  p=[[F(0),F(0)] for t in keys]
  for m,v in enumerate(R[::-1]):
   E=D+2*(len(R)-1-m);mu=[sum(t*(j*(j+1))**i for j,t in v.items()) for i in range(L+1)]
   for z,(i,j) in enumerate(keys):
    a,c2=p[z];p[z]=[17*a-24*c2+E**i*mu[j],17*c2-12*a]
  vals=M*V([[w*2**(i//2)*a,w*2**(i//2)*b2] for (i,j),(u,v) in zip(keys,p) for a,b2 in [(2*v,u) if i%2 else (u,v)]])
  row=[]
  for (i,j),(u,v) in zip(keys,vals.tolist()):
   for a in C[(-1)**i]:
    assert abs(A*a[c]*v)<H
    row.append((A*a[c]*(u+h*v)).floor())
  B.append(row)
 B=Z(B).transpose()
 if make:
  f.ctx.prec=256
  P=f.arb_mat(Z([row[:-1] for row in B.tolist()])).inv()*(A*I)
  r['P']=[[int(x.mid().floor().unique_fmpz()) for x in row] for row in P.tolist()]
 assert len(r['P'])==n and all(len(v)==n and all(type(x)==int for x in v) for v in r['P'])
 P=Z(r['P']);Y=P*B;e=z=F(0)
 for i,row in enumerate(Y.tolist()):
  h=sum(map(abs,r['P'][i]));delta=100*norm*h*b/I
  e=max(e,F(sum(abs(x-(A*I if j==i else 0)) for j,x in enumerate(row[:-1]))+2*n*h,A*I)+delta)
  z=max(z,F(abs(sum(row))+2*(n+1)*h,A*I)+delta)
 print(N,d,n,"norm,tail,e,z",float(norm),float(b),float(e),float(z),flush=True)
 assert e+z<1
 print('PASS',time.time(),flush=True)
if __name__=='__main__':
 if sys.argv[1]=='--make':
  src=Path(sys.argv[2]);p=json.load(open(src))
  r=dict(N=int(src.name.split('_')[1]),d=str(p['d']),atoms=[[t,c,j,str(round(x,6)),str(w)] for (t,c,j,x),u,w,a in p['active']])
  run(r,True);json.dump(r,open(sys.argv[3],'w'))
 else:run(json.load(open(sys.argv[1])),False)
