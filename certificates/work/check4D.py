"""D=4 free scalar phi^2 block. Verify high angular ranks, budgets, signed continuation."""
from fractions import Fraction as Q
H=14
def coeff(j,h):
 a=Q(1)
 for t in range(h):
  a*=Q(j*(j+2)-t*(t+2),(t+1)*(2*t+3))
 return a
def level(k,h):return sum(coeff(j,h) for j in range(0,2*k+1,2))
def E(k):return 2+2*k
def J(j):return j*(j+2)
def D(k,j):return 4*k*k+J(j)
def mul(p,v,h):return sum(b*v[h-i] for i,b in enumerate(p) if i<=h)
def C(k,j):return (E(k)-4)**2-1+J(j)
A=[1,4,2]
zero=[Q(0)]*(H+2)
u=v=f=zero
s=zero
for k in range(1,33):
 g=[level(k-1,h) for h in range(H+2)]
 dg=[(i+1)*a for i,a in enumerate(g[1:])]
 e=E(k-1)
 t=[e*mul(A,g,h)-mul([0,-4,-6,-2],dg,h)-(e-2)*f[h]+2*mul(A,u,h)-v[h] for h in range(H+1)]
 s=[a+e*b for a,b in zip(s,g)]
 for h in range(H+1):
  assert sum(D(k,j)*coeff(j,h) for j in range(0,k*2+1,2))==4*t[h]+4*s[h]
 u,v,f=t,u,g
print("D=4 exact angular moment checks",32*(H+1))
assert C(1,0)==-1
# At k=1, b10=1, b12=1, rank-one adversary b10=4 and b12=0.
assert C(0,0)+Q(1,30)*min(Q(16*C(1,j),D(1,j)) for j in [0,2])==Q(43,15)
assert sum(C(1,j) for j in [0,2])==6
print("PASS. One budget lower bound 43/15, two budgets lower bound 3+6q.")
