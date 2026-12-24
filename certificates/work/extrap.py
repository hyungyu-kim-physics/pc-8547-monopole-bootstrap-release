import json,sys
from fractions import Fraction as F
def stretch(r,end):
 q=(F(end)-F(r['d']))/(F(r['D'])-F(r['d']))
 r['D']=end
 for h,A in enumerate(r['transport']):
  for row in A:
   for i,w in enumerate(row): row[i]=round(w*q**(1+h))
 return r
if __name__=='__main__':
 for d in sys.argv[2:]:
  json.dump(stretch(json.load(open(sys.argv[1])),d),open('path'+d+'.json','w'))
