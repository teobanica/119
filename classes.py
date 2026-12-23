"""Finite checks for the class counts, jet coefficients and alternating labels. Pure Python 3.10+, no inputs.
The orbit enumeration and the small matrix checks do not use the counting
formula to decide what is equivalent. Keep assertions enabled.
"""
from collections import Counter
from itertools import permutations, product, combinations
from math import gcd, prod, perm

def phi(d):
    return sum(gcd(i,d)==1 for i in range(1,d+1))

def formula(n,q):
    # For primes n and q with q odd and q+1 >= 2*n.
    if n==2:
        e=1 if q%4==1 else -1
        return (3*q-4+e)//4
    a=2*perm(q-2,2*n-3)
    b=(n-1)**3*sum(q-e-n for e in [1,-1] if (q-e)%n==0)
    c=2*n*n*sum(phi(d)**2*prod(q-1-d*i for i in range(1,2*(n-1)//d))
                for d in range(2,n) if (n-1)%d==0 and (q-1)%(2*d)==0)
    f,r=divmod(a+b+c,n*n*(n-1))
    assert not r
    return f

def three(q):
    e=1 if q%3==1 else -1
    return ((q-2)*(q-3)*(q-4)+4*(q-3-e)+9*(q-3)*(q%4==1))//9

def norm(x,q):
    # Unique PGL map sending the first three labels to infinity,0,1.
    # Retain the determinant square class to distinguish the two PSL orbits.
    def v(z):return (1,z) if z<q else (0,1)
    def det(i,j):
        a,b=v(i);c,d=v(j)
        return (a*d-b*c)%q
    a,b,c=x[:3]
    A=det(c,a)
    B=det(c,b)
    # numerator A*det(z,b), denominator B*det(z,a)
    delta=A*B*det(a,b)%q
    assert delta
    scale=1 if pow(delta,(q-1)//2,q)==1 else ns(q)
    return (q,0,scale)+tuple(scale*A*det(t,b)*pow(B*det(t,a),-1,q)%q
                              for t in x[3:])

def ns(q):
    return next(i for i in range(2,q) if pow(i,(q-1)//2,q)==q-1)

def orbits(n,q):
    # Enumerate both PSL charts and close them under generators of A_n.
    base=tuple(range(2*n))
    gens=[tuple((i+1)%n for i in range(n))+base[n:],
          base[:n]+tuple(n+(j+1)%n for j in range(n))]
    for a in range(2,n):
        if gcd(a,n)==1:
            gens.append(tuple(i*a%n for i in range(n))+
                        tuple(n+j*pow(a,-1,n)%n for j in range(n)))
    seen=set()
    out=[]
    for d in [1,ns(q)]:
        for t in permutations([i for i in range(1,q) if i!=d],2*n-3):
            s=(q,0,d)+t
            if s in seen:continue
            assert norm(s,q)==s
            out.append(s)
            stack=[s]; seen.add(s)
            while stack:
                x=stack.pop()
                for g in gens:
                    y=norm(tuple(x[i] for i in g),q)
                    if y not in seen:
                        stack.append(y);seen.add(y)
    assert len(seen)==2*perm(q-2,2*n-3)
    assert len(out)==formula(n,q)
    return out

def nonsquare(s,q):
    # labels infinity,0,a,b have cross-ratio b/a
    return pow(s[3]*pow(s[2],-1,q),(q-1)//2,q)==q-1

def matrix(labels,n,q):
    # Return the true MW entries as exponents modulo 4*n*q. The Gauss
    # factor for two finite labels is i^(q mod 4 == 3) times a sign.
    h=pow(2,-1,q)
    def log(i,a,j,b):
        s,t=labels[i],labels[n+j]
        u=i*j*4*q
        if s==q:
            e=t*a*a*h+a*b
        elif t==q:
            e=-s*b*b*h-a*b
        else:
            d=(t-s)*h%q
            sign=pow(d,(q-1)//2,q)
            u+=n*q*((q%4==3)+2*(sign==q-1))
            e=-(a-b)**2*pow(4*d,-1,q)
        return (u+4*n*e)%(4*n*q)
    idx=list(product(range(n),range(q)))
    return [[log(i,a,j,b) for j,b in idx] for i,a in idx]

def dephase(H,i,j,L):
    return [[(x-row[j]-y+H[i][j])%L for x,y in zip(row,H[i])] for row in H]

def pattern(M):
    # Row/column permutations preserve these two multisets.
    return (tuple(sorted(tuple(sorted(r)) for r in M)),
            tuple(sorted(tuple(sorted(r)) for r in zip(*M))))

def separation(n,q,ls):
    # Hadamard equivalence implies agreement of the pivot (0,0) pattern
    # in the first matrix with at least one pivot in the second matrix.
    # Test every pivot. If inconclusive use individualization and
    # refinement. Disjointness
    # certifies inequivalence, but agreement by itself proves nothing.
    size=n*q
    L=4*size
    matrices=[matrix(x,n,q) for x in ls]
    sigs=[pattern(dephase(H,0,0,L)) for H in matrices]
    unresolved=set()
    for j,H in enumerate(matrices):
        for i,k in product(range(size),repeat=2):
            B=dephase(H,i,k,L)
            p=pattern(B)
            for t in range(j):
                if p!=sigs[t]:continue
                A=dephase(matrices[t],0,0,L)
                if not distinguish(A,B):
                    unresolved.add((t,j))
    assert not unresolved,(n,q,unresolved)
    print("  phase-invariant matrix comparisons:",len(ls)*(len(ls)-1)//2,"pairs distinguished")

def distinguish(A,B):
    n=len(A)
    u=[0]*n
    v=[0]*n
    x=[0]*n
    y=[0]*n
    def split(u,v,x,y):
        while True:
            old=len(set(u))+len(set(v))
            names={}
            def classify(M,r,c):
                return [names.setdefault((a,tuple(sorted(zip(row,c)))),len(names))
                        for a,row in zip(r,M)]
            u,x=classify(A,u,v),classify(B,x,y)
            if sorted(u)!=sorted(x):return True
            v,y=classify(zip(*A),v,u),classify(zip(*B),y,x)
            if sorted(v)!=sorted(y):return True
            if len(set(u))+len(set(v))==old:break
        candidates=[(k,c) for c,k in Counter(u).items() if k>1]
        if not candidates:
            # Distinct row colours determine the column multiset exactly.
            return False
        count,c=min(candidates)
        fresh=max(u)+1
        a=u.copy();a[u.index(c)]=fresh
        for i,col in enumerate(x):
            if col!=c:continue
            b=x.copy();b[i]=fresh
            if not split(a,v,b,y):return False
        return True
    return split(u,v,x,y)


def jet(q,S,T,reduce_beta=True):
    # Compute determinant by Leibniz, including both beta coefficients,
    # in F_q[beta,X]/(beta^2+3/4,X^6), or leave beta formal.
    # Coefficients stored by (X-degree, beta-degree).
    def multiply(a,b):
        ans=Counter()
        for (i,u),x in a.items():
            for (j,v),y in b.items():
                if i+j<6:
                    if reduce_beta and u+v==2:
                        ans[i+j,0]-=x*y*3*pow(4,-1,q)
                    else:
                        ans[i+j,u+v]+=x*y
        return {k:x%q for k,x in ans.items() if x%q}
    def y(z):
        return {(0,0):z%q,(2,0):pow(12*z,-1,q),(4,0):-pow(720*z**3,-1,q)}
    def det(A):
        out=Counter()
        for p in permutations(range(len(A))):
            a={(0,0):(-1)**sum(x>z for i,x in enumerate(p) for z in p[i+1:])}
            for i,j in enumerate(p):a=multiply(a,A[i][j])
            out.update(a)
        return {k:x%q for k,x in sorted(out.items()) if x%q}
    rows=((1,0),(0,1),(-1,-1))
    L=((0,1),(-1,0))
    if len(S)==2:
        # Selected row at infinity, already removed. Divide by two.
        def entry(i,j):
            h=Counter()
            for s in S:
                for r,t in zip(rows,T):
                    for key,x in y(s-t).items():h[key]+=r[i]*r[j]*x*pow(2,-1,q)
            return h
        return det([[entry(i,j) for j in range(2)] for i in range(2)])
    def cell(i,j,k,l):
        h=Counter({(1,1):L[i][k]*L[j][l]})
        for r,s in zip(rows,S):
            for v,t in zip(rows,T):
                for key,x in y(s-t).items():h[key]+=r[i]*r[k]*v[j]*v[l]*x
        return h
    ix=list(product(range(2),repeat=2))
    return det([[cell(i,j,k,l) for k,l in ix] for i,j in ix])

def check_jets():
    a=jet(17,(1,-1),(4,5,11))
    b=jet(71,(6,42,48),(21,22,52))
    print("Nonzero determinant terms by (X-degree, beta-degree) at 17 and 71:",a,b)
    assert a=={(4,0):1} and b=={(5,1):50}
    formal=jet(71,(6,42,48),(21,22,52),False)
    assert formal=={(2,0):25,(2,2):57,(4,0):66,(4,4):1,(5,1):50}
    print("Before imposing the relation on beta at q = 71:",formal)

def rank_mod(A,p):
    # Exact elimination, omitting entries to the left of the current pivot.
    n=len(A)
    r=0
    for j in range(n):
        pos=next((k for k in range(r,n) if A[k][j]),None)
        if pos is None:continue
        A[pos],A[r]=A[r],A[pos]
        ci=pow(A[r][j],-1,p)
        v=A[r][j+1:]
        for k in range(r+1,n):
            c=A[k][j]*ci%p
            if c:A[k][j+1:]=[(x-c*y)%p for x,y in zip(A[k][j+1:],v)]
        r+=1
    return r

def check_alternating(n,q,swapped):
    # Use one nonzero vector per direction. Rescaling the vector corresponds
    # to a cyclotomic automorphism fixing the nth roots of unity.
    from math import isqrt
    def prime(p):
        return p>=2 and all(p%d for d in range(2,isqrt(p)+1))
    assert prime(n) and prime(q) and 2*n<=q and n>2
    s=list(range(0,2*n,2))
    t=list(range(1,2*n,2))
    if swapped:t[0],t[1]=t[1],t[0]
    idx=list(product(range(n),repeat=2))
    # A nonzero minor after reduction is nonzero in characteristic zero.
    # A vanishing minor is inconclusive, so try further splitting primes.
    def root(m,p):
        w=next(z for z in range(2,p) if pow(z,m,p)==1)
        assert w!=1 and pow(w,m,p)==1 and prime(m)
        return w
    dirs=[(0,1)]+[(1,z) for z in range(q)]
    primes=[]
    for p in range(n*q+1,200*n*q+1,n*q):
        if not prime(p):continue
        primes.append(p)
        w=root(n,p)
        z=root(q,p)
        inv=pow(n,-1,p)
        L=[[inv*pow(w,(i-k)*(j-l)%n,p)%p for k,l in idx] for i,j in idx]
        todo=[]
        for U,V in dirs:
            M=[row.copy() for row in L]
            for a,(i,j) in enumerate(idx):
                c=(V-U*s[i])*(V-U*t[j])*pow(s[i]-t[j],-1,q)%q
                M[a][a]=(M[a][a]-pow(z,c,p))%p
            target=n*n-int(U==1 and V in s+t)
            r=rank_mod(M,p)
            assert r<=target
            if r<target:todo.append((U,V))
        dirs=todo
        if not dirs:break
    assert not dirs,(n,q,dirs)
    print("Defect zero certified:",n,q,"first two target labels swapped =",swapped,
          "auxiliary primes",primes)


if __name__=="__main__":
    if not __debug__:raise SystemExit("Enable assertions")
    check_jets()
    for n in (2,3):
        for q in (3,5,7,11,13,17,19,23,29,31):
            if 2*n>q+1:continue
            reps=orbits(n,q)
            if n==2:
                iso=sum(nonsquare(x,q) for x in reps)
                assert iso==(q-1)//(4 if q%4==1 else 2)
                print("N =",n,"q =",q,"classes =",len(reps),"isolated =",iso)
            else:
                assert len(reps)==three(q)
                print("N =",n,"q =",q,"classes =",len(reps))
            if n==3 and q==5:
                print("Order 15 representatives (5 denotes infinity):",reps)
            if q<=7:separation(n,q,reps)
    for n,q in [(5,11),(5,13),(7,13),(7,17)]:
        print("Formula only. N =",n,"q =",q,"classes =",formula(n,q))
    for n,q in [(7,17),(11,23),(11,29)]:
        for switched in [False,True]:check_alternating(n,q,switched)
