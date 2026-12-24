import exact as a, independent as b,json
from fractions import Fraction as Q
def gap(r,g,which):
 N=r['N'];L=N//2
 W=a.weights(r,4) if which==1 else b.rows(r,4)
 # TT only, stricter trial gap g. Tail boundary must move as well.
 e=12+g
 for j in range(0,17,2):
  low=max(j+1,e)
  if which==1:
   for row in a.mm(W,a.ray(N,L,j,low,j==16)):
    for i in range(0,len(row),N+1):a.pos(row[i:i+N+1])
  else:
   for row in b.product(W,b.rays(N,j,low)):
    for i in range(0,len(row),N+1):b.prove([(x,0) for x in row[i:i+N+1]])
  start=j+1 if j else g
  if start>=e:continue
  if which==1:
   B=a.block(j,N,L,10,start,e)
   for u,v in zip(a.mm(W,B[::2]),a.mm(W,B[1::2])):
    H=141421356237309504880168872420969807856967187537694
    for h in [H,H+1]:a.pos([x*10**50+y*h for x,y in zip(u,v)])
  else:
   B=b.primary(j,N,start,e)
   for u,v in zip(b.product(W,B[::2]),b.product(W,B[1::2])):b.prove(list(zip(u,v)))
if __name__=='__main__':
 import sys
 r=json.load(open('move1.0.json'))
 for s in sys.argv[1:]:
  try:gap(r,Q(s),1)
  except ValueError:print('not certified',s,flush=True);continue
  gap(r,Q(s),2)
  print('TT PASS',s,flush=True);break
