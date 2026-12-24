from fractions import Fraction as F
from math import comb
a=F(1414213562373095,10**15)
b=a+F(1,10**15)
assert a*a<2<b*b
w=[]
for i,(x,y) in enumerate([(-13198310,0),(-4853877,-18482441),(2179995,0),(1817533,8025680),(-256738,0),(-293118,-1420656)]):
    w.append([x,y,11*x-y] if i%2 else [x,-7*x,-6*x])
C=[[1,77,66],[1,5,-6],[1,-7,6]]
for i,row in enumerate(w):
    for col,t in zip(zip(*C),row):
        assert sum(j*k for j,k in zip(row,col))==(-1)**(i+1)*12*t
v=sum(12*comb(i+3,3)*(-1)**i*row[0] for i,row in enumerate(w))
def h(J,E,c):
    f=[(F(1),F(0))]
    def g(k):return F(comb(2*k,k),4**k) if k>=0 else F(0)
    for k in range(5):
        f.append(tuple((E*(2 if j==0 else 1)*sum(g(i)*f[k-i][1-j] for i in range(k+1))-(4+k)*f[k][j])/(k+1) for j in range(2)))
    A=B=F(0)
    for i in range(6):
        for l in range(i+1):
            x,y=[sum(t[j] for t in f[:i-l+1]) for j in range(2)]
            u=[1+F(J,2),-1,0,0,0,0][l]
            t=E*(3*g(l-1)-g(l))/4
            A+=w[i][c]*(x*u+2*y*t)
            B+=w[i][c]*(x*t+y*u)
    return A+min(a*B,b*B)
for c,p in enumerate([0,0,1]):
    for E in range(3-p,60,2):
        q=min(h(J,E,c) for J in [2*p,E*(E-1)])
        v+=q*32*(3-2*(b if q>=0 else a))**E*comb(E+1,3)
assert 3-2*a<F(1,5)
assert F(61,60)**10/5<F(1,2)
tail=2*3*32*21*10**8*6*4**5*2*60**10*F(1,5)**60
print('partial lower bound, floored',int(v))
assert v>100000 and tail<F(1,1000)
print('PASS including infinite tail')
