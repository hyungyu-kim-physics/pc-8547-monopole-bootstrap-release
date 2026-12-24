"""Finite falsification tests for the two spanning proofs, standard library only."""
from fractions import Fraction as F
from itertools import product
from math import comb

def rank(M):
    U={}
    for row in M:
        v=list(row)
        for j,a in U.items():
            v=[x-v[j]*y for x,y in zip(v,a)]
        if any(v):
            j=next(i for i,x in enumerate(v) if x)
            U[j]=[x/v[j] for x in v]
    return len(U)

def col(n,i):
    # P_i written in X,Y,Z. Exchange X and Z on this expression.
    x,y,z=((F(1,n),0,0),(-F(1,n),F(1,2),F(1,2)),(0,-F(1,2),F(1,2)))[i]
    return (n*z+x+y,x+y,x-y)

C=[[col(6,j//3)[i//3]*col(2,j%3)[i%3] for j in range(9)] for i in range(9)]
for i,j in product(range(9),repeat=2):
    assert sum(C[i][k]*C[k][j] for k in range(9))==(i==j)
for s in [0,1]:
    A=[[F(i==j)-(-1)**s*C[i][j] for j in range(9)] for i in range(9)]
    assert rank(A)==4+s
print('Crossing involution and ranks 4,5 verified')

def add(*a):return [sum(x) for x in zip(*a)]
def scale(v,u):return [u*x for x in v]
def mul(v,w):return [sum(v[i]*w[h-i] for i in range(h+1)) for h in range(len(v))]
def leg(j,H):
    return [F(comb(j,h)*comb(j+h,h),2**h) for h in range(H+1)]
def lap(v):
    return [h*(h+1)*v[h]+2*(h+1)**2*(v[h+1] if h+1<len(v) else 0) for h in range(len(v))]

H=12
A=[1,4,2]+[0]*(H-2)
one=[1]+[0]*H
L=[one,A]
for k in range(2,21):
    L.append(scale(add(scale(mul(A,L[-1]),2*k-1),scale(L[-2],1-k)),F(1,k)))
# u_k in the fixed-spin D->infinity limit, with q expanded before the angle.
tally=0
for ell in [0,1,2,3,8,13,25]:
    V=[leg(ell,H)]
    zero=[0]*(H+1)
    for k in range(1,21):
        # (1-q)(1-2Aq+q^2) U' = [(A-q)(1-q)+(1-2Aq+q^2)/2] U
        W=add(scale(mul(add(one,scale(A,2)),V[-1]),F(2*k-1,2)),
              scale(mul(add(one,scale(A,2)),V[-2] if k>=2 else zero),1-k),
              scale(V[-3] if k>=3 else zero,F(2*k-3,2)))
        V.append(scale(W,F(1,k)))
        exact=mul(leg(ell,H),add(*(scale(L[i],F(comb(2*(k-i),k-i),4**(k-i))) for i in range(k+1))))
        assert V[-1]==exact
        tally+=1
print(tally,'coefficientwise fixed-spin limits through angular order',H)
# At each q coefficient, the leading spin polynomial has the prefactor of (1-q)^(-3/2)
for h in range(H+1):
    for k in range(6):
        pref=add(*(scale(L[i],F(comb(2*(k-i),k-i),4**(k-i))) for i in range(k+1)))
        vals=[]
        for ell in range(h+3):
            v=mul(pref,leg(ell,H))
            for _ in range(h):v=lap(v)
            vals.append(v[0])
        for m in range(1,h+1):
            vals=[(y-x)/((j+m)*(j+m+1)-j*(j+1)) for j,(x,y) in enumerate(zip(vals,vals[1:]))]
        assert all(v==F((2*k+1)*comb(2*k,k),4**k) for v in vals)
print('78 leading spin polynomial checks passed')
