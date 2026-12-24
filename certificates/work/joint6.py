from exact import *
from extrap import stretch
from math import isqrt
def forms(r):
 A=dict(d=r['D'],V=[list(map(sum,zip(*v))) for v in zip(r['V'],*r['transport'])],N=19,L=9)
 W=weights(A,0)[0]
 H=10**100;u=isqrt(2*H*H)
 for D in [Q('0.50001'),Q('0.55'),Q('0.75'),Q('1')]:
  def p(h,j):
   a=b=0
   for w,(n,k) in zip(W,idx(19,9)):
    v=w*(D+2*h)**n*2**(n//2)*(j*j+j)**k
    if n%2:b+=v
    else:a+=v
   for i in range(h):a,b=17*a-24*b,17*b-12*a
   return a+b*Q(u,H)
  V,_=family(0,D,10);S=sum((D+2*h)*sum(v.values()) for h,v in enumerate(V))
  g=sum(w*p(h,j) for h,row in enumerate(V) for j,w in row.items())
  yield [g+6*S*p(6,j)/(12*(2*D+9)+j*(j+1)) for j in range(0,13,2)]
def optimize(end,cap):
 import copy
 A=json.load(open('witness19_1.0875_1.085.json'))
 B=copy.deepcopy(A)
 # radial derivative with vacuum subtraction at t=1
 B['V'][1][0]+=110*10**29
 B['V'][0][0]+=13*217*10**27
 lines=[]
 for a,b in zip(forms(A),forms(B)):
  assert min(a)>0
  lines.extend([(v,(w-v)) for v,w in zip(a,b)])
 pts={-Q(cap),Q(0),Q(cap)}
 for x,y in lines:
  for a,b in lines:
   if y!=b and -Q(cap)<(a-x)/(y-b)<Q(cap):pts.add((a-x)/(y-b))
 f=lambda t:min(x+y*t for x,y in lines)
 s=max(pts,key=lambda t:(f(t),t))
 print('LP',end,float(s),float(f(s)/f(Q(0))),float(f(Q(cap))/f(Q(0))),flush=True)
 for U,V in zip([A['V']]+A['transport'],[B['V']]+B['transport']):
  for u,v in zip(U,V):
   for i in range(9):u[i]+=round(s*(v[i]-u[i]))
 json.dump(A,open('joint'+end+'.json','w'))
if __name__=='__main__':optimize('1.0875','1')
