"""Independent reconstruction, sampled exactly at interpolation nodes and converted back."""
from interval import bern
from rays import *
def run(path):
 r=json.load(open(path));N=r['N'];L=N+len(r['transport'])
 points=[]
 for i in range(L+1):
  t=F(i,L);d=F(r['d'])+(F(r['D'])-F(r['d']))*t
  V=[[sum(t**l*x for l,x in enumerate(seq)) for seq in zip(*rows)] for rows in zip(r['V'],*r['transport'])]
  points.append(dict(rays(dict(V=V,N=N),d)))
  print('sample',i,flush=True)
 # change basis on unit interval by exact rational interpolation
 B=list(zip(*[bern([F(i==j) for i in range(L+1)]) for j in range(L+1)]))
 for key in points[0]:
  table=list(zip(*(p[key] for p in points)))
  for row in B:
   prove([sum(x*y for x,y in zip(row,col)) for col in table])
  print(key,'PASS',flush=True)
if __name__=='__main__':run('transportB0.95.json')
