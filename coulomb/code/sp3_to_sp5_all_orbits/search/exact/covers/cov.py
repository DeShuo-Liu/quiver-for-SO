"""Hilbert series of the double covers (trivial centre) of nilpotent orbits of sp(n): functions on G x^P g_{>=2} twisted by the square root of a semi-invariant.
   values at the two points of gq (all orders) and series through x^K, by expanding the Weyl sum around z=1"""
import sys,os,itertools
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
from gqpy import *
def hwt(lam):
    w=sorted((x for a in lam for x in range(a-1,-a,-2)),reverse=True); n=len(w)//2
    return w[:n]                                       # h-eigenvalues of e_1..e_n (>=0)
def roots(n):
    R=[]
    for i in range(n):
        for s in (2,-2): v=[0]*n; v[i]=s; R.append(tuple(v))
        for j in range(i):
            for a in (1,-1):
                for b in (1,-1): v=[0]*n; v[i]=a; v[j]=b; R.append(tuple(v))
    return R
def characters(lam):
    """list of (J, weight mu, degree) for the non-trivial characters with trivial centre: J = set of j with sqrt det q_j"""
    h=hwt(lam); n=len(h); ev=sorted({a for a in lam if a%2==0}); out=[]
    dims={j:sum(1 for a in lam if a%2==0 and a>=2*j+2) for j in range(max(lam)//2+1)}; js=[a//2-1 for a in ev]      # one j for every distinct even part
    # smallest j with the same number of parts
    rep=[min(j for j in dims if dims[j]==dims[k]) for k in js]
    for r in range(1,len(rep)+1):
        for J in itertools.combinations(sorted(rep),r):
            if sum(dims[j] for j in J)%2: continue
            deg=F2(sum(dims[j]*(2*j+1) for j in J)); mu=[0]*n
            for j in J:                              # det of the part of V_{2j+1} that belongs to even parts
                k=[i for i in range(n) if h[i]==2*j+1]; assert len(k)==dims[j]
                for i in k: mu[i]+=1
            out.append((J,tuple(mu),deg))
    return out
def F2(x): assert x%2==0,x; return x//2
def weylcos(n,L):
    """all signed permutations modulo the ones that fix every block of L"""
    for perm in itertools.permutations(range(n)):
        for s in itertools.product((1,-1),repeat=n): yield perm,s
def H(lam,mu=None,deg=0,K=4,points=(V1,V2)):
    n=sum(lam)//2; h=hwt(lam); mu=mu or (0,)*n; R=roots(n); val=lambda a:sum(x*y for x,y in zip(a,h))
    g2=[a for a in R if val(a)>=2]; u=[a for a in R if val(a)>0]; Lr=[a for a in R if val(a)==0]
    pole=len(u); eps=[pow(3,i+1,10**6+3)+7*i for i in range(n)]       # generic direction z = exp(e*eps)
    fact=[1]
    for i in range(1,pole+2): fact.append(fact[-1]*i%P)
    ifa=[inv(x) for x in fact]
    def expo(c,m=pole+1):                                             # exp(c e) through e^{m-1}
        r=[];p=1
        for i in range(m): r.append(p*ifa[i]%P); p=p*c%P
        return r
    # cosets of W/W_L: images of h determine the coset
    seen={}
    for perm,s in weylcos(n,None):
        im=[0]*n
        for i in range(n): im[perm[i]]=s[i]*h[i]
        im=tuple(im)
        if im not in seen: seen[im]=(perm,s)
    import numpy as np
    xs=[pow(v,MM,P) for v in points]; tot=[0]*len(xs); ser=[0]*(K+1)
    N=pole+1
    def mulS(a,b): 
        r=[0]*N
        for i,x in enumerate(a):
            if x:
                for j in range(N-i): r[i+j]=(r[i+j]+x*b[j])%P
        return r
    def invS(a):
        i0=inv(a[0]); r=[i0]+[0]*(N-1)
        for k in range(1,N): r[k]=-sum(a[j]*r[k-j] for j in range(1,k+1))%P*i0%P
        return r
    cache={}
    def fac(c,x):                                                     # 1/(1-x e^{c e})
        k=(c,x)
        if k not in cache: E=expo(c%P); a=[(-x*y)%P for y in E]; a[0]=(1+a[0])%P; cache[k]=invS(a)
        return cache[k]
    def den(c):                                                       # c e/(1-e^{-c e}) / c  -> series times 1/e
        k=(c,None)
        if k not in cache:
            E=expo((-c)%P,N+1) if N+1<=len(ifa) else None
            a=[(-y)%P for y in E[1:]]; cache[k]=invS(a[:N])
        return cache[k]
    for im,(perm,s) in seen.items():
        w=lambda a:sum(s[i]*a[i]*eps[perm[i]] for i in range(n))
        base=expo(w(mu)%P)
        for a in u: base=mulS(base,den(w(a)))
        for q,x in enumerate(xs):
            r=base
            for a in g2: r=mulS(r,fac(w(a)%P,x))
            tot[q]=(tot[q]+r[pole])%P
        if K>=0:                                                      # power series in x: list of series in e
            S=[base]+[[0]*N for _ in range(K)]
            for a in g2:
                E=expo(w(a)%P)
                for k in range(1,K+1): t=mulS(S[k-1],E); S[k]=[(p+q2)%P for p,q2 in zip(S[k],t)]
            for k in range(K+1): ser[k]=(ser[k]+S[k][pole])%P
    d=deg; vals=tuple(t*pow(x,d,P)%P for t,x in zip(tot,xs)); sr=[0]*d+[x if x<P//2 else x-P for x in ser]
    return vals,sr[:K+1]
if __name__=='__main__':
    for lam in [(4,2),(3,3),(4,1,1)]:
        nm='sp3_'+'.'.join(map(str,lam)); v,s=H(lam); print(nm,v==orbs(nm),s,series(nm,4))
        for J,mu,d in characters(lam): v,s=H(lam,mu,d); print('  character',J,mu,d,s)
