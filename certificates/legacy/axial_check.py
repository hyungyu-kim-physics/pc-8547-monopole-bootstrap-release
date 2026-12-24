"""Independent axial proof using outward radical bounds and rational Bernstein tests."""
from rays import *
from math import prod,lcm
from box import pos
def addp(a,b):
 a=a+[0]*max(0,len(b)-len(a));b=b+[0]*max(0,len(a)-len(b))
 return [x+y for x,y in zip(a,b)]
def mul(a,b):
 t=[0]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):t[i+j]+=x*y
 return t
def verify():
 z=json.load(open('axis93.json'));N=z['N'];K=z['K']
 assert (N,K,F(z['d']),F(z['g']))==(19,13,F(93,100),F('2.999999'))
 f,_=jets(F(z['d']),N)
 a,b=1,1
 for _ in range(256):a,b=a+2*b,a+b
 lo=F(a,b);hi=F(2*b,a)
 assert lo**2<2<hi**2
 for i in range(9):
  h=F(2 if (i//3==2)^(i%3==2) else z['g'] if i==4 else '.5')
  c=[x*y for x in coeff(6,i//3) for y in coeff(2,i%3)]
  v=z['v'];w=[v[9*k+i]-(-1)**k*sum(s*t for s,t in zip(c,v[9*k:])) for k in range(N+1)]
  p=[sum(x*y for x,y in zip(w,q)) for q in zip(*f)]
  if i==0:assert p[0]>0
  A=B=[0];r,s=1,0
  for k in range(K+2):
   u=t=[0]
   for value in p[::-1]:
    u,t=addp([value],mul(t,[2*(h+2*k),2])),mul(u,[h+2*k,1])
   if k<=K:
    den=[F(comb(2*k,k),4**k)]
    for j in range(K):den=mul(den,[h+j+(F(1,2) if j>=k else 0),1])
    A=addp(A,mul(den,addp(scale(u,r),scale(t,2*s))))
    B=addp(B,mul(den,addp(scale(u,s),scale(t,r))))
    r,s=17*r-24*s,17*s-12*r
  for x,y in [(A,B),(u,t)]:
   while x[-1]==y[-1]==0:x,y=x[:-1],y[:-1]
   v=[(xx+yy*(lo if yy>=0 else hi))*8**j/comb(len(x)-1,j) for j,(xx,yy) in enumerate(zip(x,y))]
   m=lcm(*(q.denominator for q in v));pos([int(q*m) for q in v])
  print(i,'rational enclosure PASS')
if __name__=='__main__':verify()
