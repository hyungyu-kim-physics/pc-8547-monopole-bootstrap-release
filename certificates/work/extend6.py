"""Reverse and extend the t interval with a common positive integer multiplier."""
from math import comb
import json
r=json.load(open('joint1.0875.json'))
r['d']='1.08775';r['D']='1.085'
a=[r['V']]+r['transport']
b=[[[sum(comb(i,h)*(-1)**(i-h)*11**h*10**(4-i)*a[i][k][c] for i in range(h,5)) for c in range(9)] for k in range(110)] for h in range(5)]
r['V']=b[0];r['transport']=b[1:]
json.dump(r,open('extend.json','w'))
