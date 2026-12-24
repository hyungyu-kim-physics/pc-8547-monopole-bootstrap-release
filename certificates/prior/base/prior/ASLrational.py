"""Independent exact positive rays in Q[sqrt(2)] by compactification."""
from fractions import Fraction as F
from math import comb,lcm
import sys,json
def mul(w,t):
 a,b=w;c,d=t
 return a*c+2*b*d,a*d+b*c
def add(w,t):return w[0]+t[0],w[1]+t[1]
def scale(w,t):return w[0]*t,w[1]*t
def pos(w):
 a,b=w
 if a>=0 and b>=0:return a+b>0
 if a>=0:return a*a>2*b*b
 if b>0:return 2*b*b>a*a
 return False
def check_half(Q):
 m=len(Q)-1
 L=lcm(*(comb(m,i) for i in range(m+1)))
 def rec(y,d=0):
  if all(map(pos,y)):return d
  assert d<=28 and pos(y[0]) and pos(y[-1]),'failed ray'
  l=[];r=[]
  for i in range(m+1):
   l.append(scale(y[0],2**(m-i)));r.append(scale(y[-1],2**(m-i)))
   y=[add(a,b) for a,b in zip(y,y[1:])]
  return max(rec(l,d+1),rec(r[::-1],d+1))
 return rec([scale(c,(L//comb(m,i))*8**i) for i,c in enumerate(Q)])
def M(n):
 a=F(1,n);h=F(1,2)
 return [[a,(n+1)*h-a,(n-1)*h],[a,h-a,-h],[a,-h-a,h]]
def test(path):
 z=json.load(open(path));v=z['v'];N=z['N'];K=z['K'];d=F(z['d']);g=F(z['g'])
 assert F(1,2)<=d and F(1,2)<=g<=3 and len(v)==9*(N+1)
 A,B=M(6),M(2)
 y=[[F(1)]+[F(0)]*N]
 for n in range(N):
  h=[sum(F(comb(2*i,i),4**i)*y[n-i][j] for i in range(n+1)) for j in range(N+1)]
  y.append([((h[j-1] if j else 0)-(n+2*d)*y[n][j])/(n+1) for j in range(N+1)])
 for c in range(9):
  b=F(2 if ((c%3==2)^(c//3==2)) else g if c==4 else F(1,2))
  w=[v[n*9+c]-(-1)**n*sum(A[i//3][c//3]*B[i%3][c%3]*v[n*9+i] for i in range(9)) for n in range(N+1)]
  p=[sum(y[n][j]*w[n] for n in range(N+1)) for j in range(N+1)]
  if c==0:assert p[0]>0
  L=lcm(*(t.denominator for t in p));p=[int(t*L) for t in p]
  def shift(k):
   den=2*b.denominator; h=(b+2*k)*den; assert h.denominator==1
   h=int(h)
   out=[]
   for j in range(N+1):
    r=[0,0]
    for i in range(j,N+1):r[i%2]+=p[i]*comb(i,j)*h**(i-j)*den**(N-i+j)*2**(i//2)
    out.append(tuple(r))
   return out
  tail=check_half(shift(K+1))
  q=[(0,0)]*(N+K+1);r=(1,0)
  for k in range(K+1):
   h=shift(k)
   for j in range(K):
    den=b.denominator; a=int(2*b*den)+(2*j+(j>=k))*den
    h=[add(scale(x,a),scale(y,2*den)) for x,y in zip(h+[(0,0)],[(0,0)]+h)]
   q=[add(x,mul(yy,scale(r,comb(2*k,k)*4**(K-k)))) for x,yy in zip(q,h)]
   r=mul(r,(17,-12))
  print(path,c,tail,check_half(q),flush=True)
if __name__=='__main__':
 for arg in sys.argv[1:]:test(arg)
