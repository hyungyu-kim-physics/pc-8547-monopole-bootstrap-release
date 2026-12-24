"""Signed SS scalar envelope on [1/2,1]. Run in a fresh interpreter."""
import exact as a,independent as b
import json,sys,time
from fractions import Fraction as F
def run(f,method):
 r=json.load(open(f));assert r['T']==12 and r['N']==19
 old=a.family;alt=b.levels;b.T=12
 W=b.rows(r,0) if method else a.weights(r,0)
 # prove a strictly negative action in the omitted band at the starting external dimension
 x=y=0
 for (n,h),v in zip(a.idx(19,9),W[0]):
  z=v*F(12501,1000)**n*2**(n//2)*20**h
  if n%2:y+=z
  else:x+=z
 assert (x<0 and (y<=0 or x*x>2*y*y)) or y<0 and 2*y*y>x*x
 for j in range(0,13,2):
  if not method:
   def trial(l,d,t):
    R,G=old(l,d,t)
    s=sum((d+2*h)*sum(v.values()) for h,v in enumerate(R[:-1]))
    R[-1]={j:6*s/(12*(2*d+9)+j*(j+1))}
    return R,G
   a.family=trial;a.samples.cache_clear();a.block.cache_clear()
   B=a.block(0,19,9,12,F(1,2),F(1))
   for u,v in zip(a.mm(W,B[::2]),a.mm(W,B[1::2])):
    for h in [141421356237309504880168872420969807856967187537694,141421356237309504880168872420969807856967187537695]:
     a.pos([10**50*x+h*y for x,y in zip(u,v)])
  else:
   def trial(l,d):
    R,G=alt(l,d)
    def gap(k):return 24*d+108+k*k+k
    # sum entire true level with the Casimir weights instead
    mass=sum(gap(k)*v for k,v in R[-1].items())
    assert mass==6*sum((d+2*h)*sum(v.values()) for h,v in enumerate(R[:-1]))
    R[-1]={j:mass/gap(j)}
    return R,G
   b.levels=trial;b.vals.cache_clear();b.primary.cache_clear()
   B=b.primary(0,19,F(1,2),F(1))
   for u,v in zip(b.product(W,B[::2]),b.product(W,B[1::2])):b.prove(list(zip(u,v)))
  print(method,'branch',j,time.time(),flush=True)
 print('PASS signed',f,method)
if __name__=='__main__':run(sys.argv[1],int(sys.argv[2]))
