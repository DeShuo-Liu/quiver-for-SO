"""number of independent commuting functions on O_lam (in sp(n)) from chains of subalgebras (Casimirs of all members), against D = dim/2.
x in O_lam as a 2n x 2n matrix over F_p with x^T J + J x = 0.  A subalgebra is given by its projection; the vector field of a Casimir tr(p(x)^j) is [p(x)^(j-1), x]."""
import sys,random,itertools
from functools import lru_cache
P=2147483629
def mm(A,B):
    Bt=list(zip(*B)); return [[sum(a*b for a,b in zip(r,c))%P for c in Bt] for r in A]
def inv(a): return pow(a,P-2,P)
def minv(A):
    n=len(A); M=[list(r)+[int(i==j) for j in range(n)] for i,r in enumerate(A)]
    for c in range(n):
        p=next(r for r in range(c,n) if M[r][c]); M[c],M[p]=M[p],M[c]; q=inv(M[c][c]); M[c]=[x*q%P for x in M[c]]
        for r in range(n):
            if r!=c and M[r][c]: f=M[r][c]; M[r]=[(x-f*y)%P for x,y in zip(M[r],M[c])]
    return [r[n:] for r in M]
def rank_add(basis,v):
    """basis: dict pivot -> row ; returns True if v is new"""
    v=list(v)
    for p,r in basis.items():
        if v[p]:
            f=v[p]; v=[(x-f*y)%P for x,y in zip(v,r)]
    for i,x in enumerate(v):
        if x:
            q=inv(x); v=[y*q%P for y in v]
            for p in basis:
                if basis[p][i]:
                    f=basis[p][i]; basis[p]=[(a-f*b)%P for a,b in zip(basis[p],v)]
            basis[i]=v; return True
    return False
def J(n):
    # pairs (2i,2i+1): J = diag of [[0,1],[-1,0]]
    M=[[0]*(2*n) for _ in range(2*n)]
    for i in range(n): M[2*i][2*i+1]=1; M[2*i+1][2*i]=P-1
    return M
def rand_sp(n,rng):
    """random element of Sp(2n): product of random transvections"""
    N=2*n; g=[[int(i==j) for j in range(N)] for i in range(N)]
    for _ in range(4*n+4):
        v=[rng.randrange(P) for _ in range(N)]; c=rng.randrange(1,P)
        # T(x)=x+c w(x,v) v , w(x,v)= x^T J v
        Jv=[0]*N
        for i in range(n): Jv[2*i]=v[2*i+1]; Jv[2*i+1]=(-v[2*i])%P
        T=[[(int(i==j)+c*v[i]*Jv[j])%P for j in range(N)] for i in range(N)]
        g=mm(T,g)
    return g
def nilp(lam):
    """element of O_lam in the basis with J above: blocks of even size a on their own, odd sizes in pairs"""
    n=sum(lam)//2; N=2*n; X=[[0]*N for _ in range(N)]; pos=0
    evens=[a for a in lam if a%2==0]; odds=sorted([a for a in lam if a%2],reverse=True)[::2]
    # work with Darboux pairs e_i=2i, f_i=2i+1, w(e_i,f_i)=1
    for a in evens:
        k=a//2; idx=[pos+i for i in range(k)]; pos+=k
        # e_1 -> e_2 -> .. -> e_k -> f_k -> -f_{k-1} ..: x e_i = e_{i+1}, x f_{i+1} = -f_i, x e_k = f_k
        for i in range(k-1): X[2*idx[i+1]][2*idx[i]]=1; X[2*idx[i]+1][2*idx[i+1]+1]=P-1
        X[2*idx[-1]+1][2*idx[-1]]=1
    for a in odds:
        idx=[pos+i for i in range(a)]; pos+=a
        for i in range(a-1): X[2*idx[i+1]][2*idx[i]]=1; X[2*idx[i]+1][2*idx[i+1]+1]=P-1
    return X
def element(lam,seed=1):
    rng=random.Random(seed); n=sum(lam)//2; g=rand_sp(n,rng); return mm(mm(g,nilp(lam)),minv(g))
def bracket(A,B):
    C=mm(A,B); D=mm(B,A); return [(x-y)%P for r,s in zip(C,D) for x,y in zip(r,s)]
def isC(p): return all(p.count(a)%2==0 for a in set(p) if a%2)
def parts(n,m=None):
    if m is None: m=n
    if n==0: yield (); return
    for k in range(min(n,m),0,-1):
        for r in parts(n-k,k): yield (k,)+r
def tr(p): return tuple(sum(1 for a in p if a>i) for i in range(p[0])) if p else ()
def dimC(p):
    n=sum(p)//2; return n*(2*n+1)-(sum(x*x for x in tr(p))+sum(1 for a in p if a%2))//2
if __name__=='__main__':
    for n in (1,2,3):
        for lam in parts(2*n):
            if isC(lam) and lam[0]>1:
                x=element(lam); JJ=J(n); xt=[list(r) for r in zip(*x)]; A=mm(xt,JJ); B=mm(JJ,x); assert all((a+b)%P==0 for r,s in zip(A,B) for a,b in zip(r,s))
                N=2*n; b={}
                rng=random.Random(5)
                for _ in range(n*(2*n+1)+2):
                    S=[[0]*N for _ in range(N)]
                    for i in range(N):
                        for j in range(i,N): S[i][j]=S[j][i]=rng.randrange(P)
                    y=mm(JJ,S); rank_add(b,bracket(y,x))
                print(lam,dimC(lam),len(b))
