"""Independent direct tensor construction and half-line Sturm check. Supply certificate paths as argv."""
import json,sys,sympy as s
def C(n):
 rows=[]; swap=[]
 for i,j,k,l in [(1,1,2,2),(1,2,2,1),(1,2,1,2)]:
  def project(i,j,k,l):
   A=int(i==j and k==l);B=int(i==l and j==k);Z=int(i==k and j==l)
   return [s.Rational(A,n),s.Rational(B+Z,2)-s.Rational(A,n),s.Rational(B-Z,2)]
  rows.append(project(i,j,k,l));swap.append(project(k,j,i,l))
 return s.Matrix(rows).inv()*s.Matrix(swap)
M=s.kronecker_product(C(6),C(2))
X=s.Symbol("X")
for path in sys.argv[1:]:
 z=json.load(open(path)); d=s.Rational(z["d"]); gap=s.Rational(z["g"]);N=z["N"];a=s.Matrix(N+1,9,z["v"])
 # (1+x) f'=(X(1-x)^(-1/2)-2d)f.
 f=[s.S.One]
 for j in range(N):
  f.append(s.expand((X*sum(s.binomial(2*k,k)*f[j-k]/4**k for k in range(j+1))-(2*d+j)*f[j])/(j+1)))
 T=sum((f[j]*a[j,:]*(s.eye(9)-(-1)**j*M) for j in range(N+1)),s.zeros(1,9))
 assert T[0].subs(X,0)>0
 for i in range(9):
  E=2 if (i%3==2)^(i//3==2) else gap if i==4 else s.Rational(1,2)
  b=s.Rational(14142135,10000000)*E
  P=s.Poly(T[i],X)
  assert P.eval(b)>0 and P.count_roots(b,s.oo)==0
 print(path,d,gap,'Sturm PASS')
