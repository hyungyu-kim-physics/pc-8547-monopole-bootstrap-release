"""Direct exact coefficient signs for joint signed Casimir witness."""
from scalar import *
def check(f):
 N=f['N'];d=F(f['d']);g=F(f['g']);z=F(f['z']);u=f['u'];ng=f['ng'];V=f['V']
 assert F(1,2)<=d and 1<g<=3 and N>=3 and N%2 and ng>0
 assert z==g+2 and u in (0,2) and all(type(v)==int for v in V)
 I,W=pairs(N,d);edge=min(g,3)+4
 a=[sum(x*y for x,y in zip(V,t))*2**(n//2) for (n,k),t in zip(I,zip(*W))]
 def dual(D,j):return [sum(v*D**n*(j*(j+1))**k for (n,k),v in zip(I,a) if n%2==h) for h in (0,1)]
 count=0
 def positive(x,y):
  nonlocal count
  count+=1
  if y<0:assert x>0 and x*x>2*y*y
  if y>=0:assert x>0 or (x<=0 and 2*y*y>x*x)
 positive(*dual(0,0))
 positive(*[-v for v in dual(z,u)])
 for m in range(N+1):
  for h in range(N//2+1):
   c=[0,0]
   for (n,k),val in zip(I,a):
    c[n%2]+=val*F(comb(h,k),comb(N//2,k))*sum(comb(n+k,i)*comb(k,m-i)*edge**(n+k-i)*(edge-1)**(k-m+i) for i in range(max(0,m-k),min(n+k,m)+1))
   positive(*c)
 t=len(W)
 for l,b in [(0,g),(2,F(3)),(4,F(5))]:
  while b<edge:
   e=min(b+F(1,ng),edge);v=V[t];t+=1
   for m in range(N+1):
    def local(D,j):
     return [sum(val*(j*(j+1))**k*sum(comb(n,i)*D**(n-i)*(e-b)**i*F(comb(m,i),comb(N,i)) for i in range(min(n,m)+1)) for (n,k),val in zip(I,a) if n%2==h) for h in (0,1)]
    x=b+(e-b)*m/N
    r,s=local(b,l);positive(r+6*x*v,s)
    for j in range(max(0,l-2),l+3,2):
     r,s=local(b+2,j);D=4*x-2+j*(j+1)-l*(l+1)
     assert D>0
     positive(17*r-24*s-D*v,17*s-12*r)
   b=e
 assert len(V)==t
 print('PASS',N,d,g,'negative action at',z,u,'checks',count,flush=True)
if __name__=='__main__':
 assert __debug__
 for file in sys.argv[1:] or ['scalar.json']:check(json.load(open(file)))
