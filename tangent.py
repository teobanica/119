"""Direct rank test of dephased row orthogonality for small F3 lifts. Python 3, NumPy."""
import numpy as np
from itertools import permutations
from math import isqrt

def split(q,low):
    p = 1+3*q*(1+low//(3*q))
    while any(p%d == 0 for d in range(2,isqrt(p)+1)):
        p += 3*q
    def root(n):
        return next(v for v in (pow(i,(p-1)//n,p) for i in range(2,p)) if v != 1)
    return p,root(3),root(q)

def rank(B,p):
    A = B.copy()
    d = 0
    for j in range(A.shape[1]):
        pivots = np.flatnonzero(A[d:,j])
        if not len(pivots):continue
        i = d + int(pivots[0])
        A[[d,i]] = A[[i,d]]
        rows = d+pivots[1:]
        if len(rows):
            A[rows,j:] = (A[rows,j:]*A[d,j] - A[rows,j,None]*A[d,j:])%p
        d += 1
    return d

def test(q,s,t,low=0):
    # q stands for infinity. Use unnormalized overlaps of the MUB.
    # Row/column factors disappear from the row equations up to scaling.
    p,w,z=split(q,low)
    def basis(c,sign):
        if c==q:return np.eye(q,dtype=np.int64)
        return np.array([[pow(z,sign*(c*x*x*((q+1)//2)+x*a)%q,p)
                      for a in range(q)] for x in range(q)],dtype=np.int64)
    H=np.block([[pow(w,i*j,p)*(basis(u,-1).T@basis(v,1))%p
              for j,v in enumerate(t)] for i,u in enumerate(s)])
    n=3*q
    assert H.min()>0 and H.max()<p
    inv=np.array([[pow(int(a),-1,p) for a in row] for row in H])
    assert np.all((H@inv.T-n*np.eye(n,dtype=np.int64))%p==0)
    # Complexifying the equations for real phases gives both orientations.
    B=np.zeros((n*(n-1),n,n-1),dtype=np.int64)
    for k,(i,j) in enumerate(permutations(range(n),2)):
        B[k,i]=H[i,1:]*inv[j,1:]%p
        B[k,j]=-B[k,i]%p
    r=rank(B[:,1:].reshape(n*(n-1),-1),p)
    print(q, s,t, 'mod',p,'rank',r,'columns',(n-1)**2)
    if r!=(n-1)**2:
        assert p<100000
        test(q,s,t,p)

for q in (5,7,11,13):
    test(q,[q,0,1],[2,3,4])
    if q>=7:test(q,[0,1,2],[3,4,5])
