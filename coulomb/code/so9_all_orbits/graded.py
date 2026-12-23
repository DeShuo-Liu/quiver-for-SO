"""Hilbert series of an orbit closure of so(N) graded by the weight along e1:
   sum over highest weights of (multiplicity at each power of t) x (number of weights with e1 component q)."""
from math import comb
from jm import *
def weyl_reflect(alg,N,v):
    """v = 2(mu+rho): make it dominant, return sign and vector (0 if singular)"""
    r=len(v); s=1; w=list(v)
    for i in range(r):                                # sort by |.| with sign of the permutation
        for j in range(r-1-i):
            if abs(w[j])<abs(w[j+1]): w[j],w[j+1]=w[j+1],w[j]; s=-s
    neg=[i for i in range(r) if w[i]<0]
    if N%2: 
        s*=(-1)**len(neg); w=[abs(x) for x in w]
        if 0 in w: return 0,None
    else:
        if len(neg)%2: 
            w=[abs(x) for x in w]; w[-1]=-w[-1]
        else: w=[abs(x) for x in w]
    a=[abs(x) for x in w]
    if len(set(a))<r: return 0,None
    return s,tuple(w)
@lru_cache(None)
def e1weights(N,lam2):
    """number of weights of V with 2(lambda+rho)=lam2 for each value of the e1 component (partially specialised Weyl formula)"""
    r=N//2; pos=roots('so',N); rho2=[sum(v[i] for v in pos) for i in range(r)]
    sub=[v for v in pos if v[0]==0]; den=1
    for v in sub: den*=sum(a*b for a,b in zip(v,rho2))
    n=N-2                                             # roots with e1 component 1
    num={}
    for i in range(r):                                # cosets: which entry goes to position 1, with which sign
        for sg in (1,-1):
            rest=list(lam2[:i]+lam2[i+1:]); s=(-1)**i
            if N%2: s*=sg
            elif sg==-1: 
                if r>1: rest[-1]=-rest[-1]
            w=[sg*lam2[i]]+rest; d=s
            for v in sub: d*=sum(a*b for a,b in zip(v,w))
            assert d%den==0; e=(w[0]-rho2[0]); assert e%2==0
            num[e//2]=num.get(e//2,0)+d//den
    # divide by (1-1/z)^n
    top=max(num); out={}; 
    poly=dict(num); q=top; low=min(num)
    while q>=low:
        c=poly.get(q,0)
        if c:
            out[q]=c
            for j in range(1,n+1): poly[q-j]=poly.get(q-j,0)-c*(-1)**j*comb(n,j)
        q-=1
    return {k:v for k,v in out.items() if v}
def graded_exact(p,K):
    N=sum(p); r=N//2; pos=roots('so',N); rho2=[sum(v[i] for v in pos) for i in range(r)]
    h=sorted([a-1-2*i for a in p for i in range(a)],reverse=True)[:r]
    g2=[v for v in pos+[tuple(-x for x in v) for v in pos] if sum(x*y for x,y in zip(v,h))>=2]
    D=[{(0,)*r:1}]+[{} for _ in range(K)]
    for v in g2:
        for d in range(1,K+1):
            for m,c in list(D[d-1].items()):
                q=tuple(a+b for a,b in zip(m,v)); D[d][q]=D[d].get(q,0)+c
    res=[]
    for d in range(K+1):
        mult={}
        for m,c in D[d].items():
            s,w=weyl_reflect('so',N,[2*a+b for a,b in zip(m,rho2)])
            if s: mult[w]=mult.get(w,0)+s*c
        out={}
        for w,c in mult.items():
            if c<0: raise ValueError('negative multiplicity')
            if c:
                for q,x in e1weights(N,w).items(): out[q]=out.get(q,0)+c*x
        res.append(out)
    return res
