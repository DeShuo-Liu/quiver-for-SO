"""Exact Hilbert series of the orbits of height two, from the known decomposition of the functions into irreducible representations (no quiver, no monopole formula):
 (2^2k,1^m) of so(N): sum over partitions mu with at most k rows of V(mu1,mu1,...,muk,muk) t^(2|mu|);  (2^k,1^(2n-2k)) of sp(n): sum of V(2 mu) t^(2|mu|), at most k rows;
 (3,1^(N-3)) of so(N): sum over a,b of V(a+2b,a) t^(2a+4b).
 numerator(alg,lam) gives D and the numerator over (1-t^2)^(2D), whose degree in t^2 is D (it is a palindrome, which is checked)."""
from fractions import Fraction as F
from math import comb
from functools import lru_cache
def dim(alg,N,w):
    """Weyl dimension formula for so(N) or sp(N/2), highest weight w in the standard basis"""
    n=N//2; w=list(w)+[0]*(n-len(w)); num=den=1
    if alg=='sp': rho=[n-i for i in range(n)]
    elif N%2: rho=[F(2*(n-i)-1,2) for i in range(n)]
    else: rho=[n-1-i for i in range(n)]
    l=[a+b for a,b in zip(w,rho)]; r=F(1)
    for i in range(n):
        for j in range(i+1,n): r*=F(l[i]*l[i]-l[j]*l[j])/F(rho[i]*rho[i]-rho[j]*rho[j])
        if alg=='sp' or N%2: r*=F(l[i])/F(rho[i])
    assert r.denominator==1; r=int(r)
    return r
def parts(n,k,m=None):
    if n==0: yield (); return
    if k==0: return
    for a in range(min(n,m or n),0,-1):
        for p in parts(n-a,k-1,a): yield (a,)+p
def dimorb(alg,lam):
    t=[sum(1 for x in lam if x>i) for i in range(lam[0])]; N=sum(lam); odd=sum(1 for x in lam if x%2)
    return (N*(N-1)//2-(sum(x*x for x in t)-odd)//2)//2 if alg=='so' else (N*(N+1)//2-(sum(x*x for x in t)+odd)//2)//2
def series(alg,lam,K):
    N=sum(lam); out=[0]*(K+1)
    if alg=='so' and lam[0]==3:
        for b in range(K//2+1):
            for a in range(K-2*b+1): out[a+2*b]+=dim(alg,N,(a+2*b,a))
        return out
    k=lam.count(2)//(2 if alg=='so' else 1)
    for d in range(K+1):
        for mu in parts(d,k):
            w=[x for y in mu for x in (y,y)] if alg=='so' else [2*x for x in mu]; out[d]+=dim(alg,N,w)
    return out
@lru_cache(None)
def numerator(alg,lam):
    D=dimorb(alg,lam); s=series(alg,lam,D); c=[(-1)**i*comb(2*D,i) for i in range(D+1)]; nu=[sum(c[j]*s[i-j] for j in range(i+1)) for i in range(D+1)]
    assert nu==nu[::-1],(alg,lam,nu); return D,nu
def value(nu,D,x,P): return sum(c*pow(x,i,P) for i,c in enumerate(nu))%P*pow(pow(1-x,2*D,P),P-2,P)%P
