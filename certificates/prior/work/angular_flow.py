from exact import family, Q
from math import comb
def check(l,d,T,p):
 H,_=family(l,d,T)
 def row(v):return [sum(v[j]*Q(comb(j,h)*comb(j+h,h),2**h) for j in v) for h in range(p+2)]
 sums=list(map(row,H))
 def mul(v,w):return [sum(v[i]*w[n-i] for i in range(min(n+1,len(v)))) for n in range(p+1)]
 def add(*v):return [sum(r) for r in zip(*v)]
 def scale(a,v):return [a*x for x in v]
 A=[1,4,2];B=[0,-4,-6,-2]
 R=[Q(0)]*(p+1);prev=R;S=R
 count=0
 for k in range(1,T//2+1):
  m=k-1;t=sums[m];E=d+2*m
  u=add(scale(E,mul(A,t)),scale(-1,mul(B,[(i+1)*t[i+1] for i in range(p+1)])))
  if m:u=add(u,scale(2,mul(A,R)),scale(-1,prev),scale(-E+2,sums[m-1]))
  prev,R=R,u
  S=add(S,scale(E,t));rhs=add(scale(4,R),scale(2,S))
  for h in range(p+1):
   lhs=(2*k*(2*d+2*k-3)-l*(l+1)+h*(h+1))*sums[k][h]+2*(h+1)**2*sums[k][h+1]
   assert rhs[h]==lhs,(l,d,k,h,lhs,rhs[h])
   count+=1
 return count
if __name__=='__main__':
 for T in (10,12,14,16,20,24,32):
  print(T,sum(check(l,d,T,12) for l,d in [(0,Q(50001,100000)),(0,Q(3)),(1,Q(2)),(2,Q(3)),(4,Q(29,4)),(15,Q(16)),(40,Q(86))]),flush=True)
