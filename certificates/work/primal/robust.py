import json
for p,B in [('P11',1140000),('P11a',690000),('P13',1473000),('P13a',2470000)]:
 M=json.load(open(p+'.json'))['P']
 assert max(sum(map(abs,row)) for row in M)<B*10**70
 print(p,B)
