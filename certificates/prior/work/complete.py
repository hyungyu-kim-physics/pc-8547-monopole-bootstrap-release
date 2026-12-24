from primal5 import *
import primal5 as p
p.H=10**150;p.S=isqrt(2*p.H*p.H)
def prove(r):
 r['T']=44
 n=135
 assert r['N']==9 and len(r['atoms'])==n and all(x[0]=='p' for x in r['atoms'])
 # Direct projected row polynomial majorant
 k=23;q=Q(29438,10**6)
 assert (17-q)**2<288
 bound=Q(0)
 for _,c,l,x,w in r['atoms']:
  D=Q(x);V=family(l,D,44)[0]
  s=sum((D+2*h)*sum(v.values()) for h,v in enumerate(V))
  th=q*(Q(k+2,k+1)+3*D/(2*k*(k+1)))*(1+2/(1+D+2*k))**9
  assert th<1
  bound+=Q(w)*3*s*q**k*(1+D+2*k)**9/(2*k*(k-1)*(1-th))
 # Get a sharp constant from polynomial coefficients
 d=Q(r['d']);keys=idx(9,4);U=basis(9,4)
 assert all(abs(y)<=100 for a in [1,-1] for z in pivot(a) for y in z)
 pref={};C=0
 for n,k in keys:
  pref[n,k]=Q(1) if not n+k else -(2*d+2*k+n-1)*pref[n-1,k]/n if n else (d+k-1)*pref[n,k-1]/k
 for m,h in keys:
  C=max(C,sum(abs(sum(pref.get((m-n,h-k),0)*row[i] for (n,k),row in zip(keys,U))/U[0][0])*2**p for i,(p,j) in enumerate(keys)))
 n=135;B=list(cols(r));v=list(map(sum,zip(*B)));G=A*I
 e=z=0
 assert len(r['P'])==135
 for i,row in enumerate(r['P']):
  assert len(row)==135
  h=sum(map(abs,row));delta=h*bound*100*C/I
  e=max(e,Q(sum(abs(sum(x*y for x,y in zip(row,col))-(G if j==i else 0)) for j,col in enumerate(B[:-1]))+n*h,G)+delta)
  z=max(z,Q(abs(sum(x*y for x,y in zip(row,v)))+(n+1)*h,G)+delta)
 print('C,tail,e,z',float(C),float(bound),float(e),float(z),flush=True)
 assert e+z<1
 print('PASS full blocks, jet 9',r['d'])
if __name__=='__main__':prove(json.load(open(sys.argv[1])))
