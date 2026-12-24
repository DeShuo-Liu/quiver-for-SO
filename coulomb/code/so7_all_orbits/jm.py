"""Hilbert series of (the normalisation of) any nilpotent orbit closure of so(N) or sp(N), graded by t^2 per moment-map entry.
Method: Jacobson-Morozov resolution  G x_P g_{>=2} -> closure, vanishing of higher cohomology, and
   chi(G/B, S^d(g_{>=2}^*)) = sum over weights mu of S^d of (signed Weyl dimension of mu)."""
import itertools, sys
from fractions import Fraction
from functools import lru_cache
def partitions(n,mx=None):
    mx=mx or n
    if n==0: yield (); return
    for a in range(min(n,mx),0,-1):
        for p in partitions(n-a,a): yield (a,)+p
def ok(alg,p):
    from collections import Counter
    c=Counter(p)
    return all(m%2==0 for a,m in c.items() if (a%2==0)==(alg=='so'))
def transpose(p): return tuple(sum(1 for a in p if a>i) for i in range(p[0])) if p else ()
def special(alg,p):
    """Collingwood-McGovern 6.3.7"""
    t=transpose(p)
    N=sum(p)
    if alg=='so' and N%2==1: return ok('so',t)
    if alg=='so': return ok('sp',t)
    return ok('sp',t)
def dimorb(alg,p):
    N=sum(p); t=transpose(p); odd=sum(1 for a in p if a%2)
    if alg=='so': return N*(N-1)//2-(sum(a*a for a in t)-odd)//2
    return N*(N+1)//2-(sum(a*a for a in t)+odd)//2
def roots(alg,N):
    r=N//2; R=[]
    for i in range(r):
        for j in range(i+1,r):
            for s in (1,-1):
                v=[0]*r; v[i]=1; v[j]=s; R.append(tuple(v))
        if alg=='so' and N%2==1: v=[0]*r; v[i]=1; R.append(tuple(v))
        if alg=='sp': v=[0]*r; v[i]=2; R.append(tuple(v))
    return R
def hseries(alg,p,K):
    N=sum(p); r=N//2; pos=roots(alg,N)
    h=sorted([a-1-2*i for a in p for i in range(a)],reverse=True)[:r]
    allr=pos+[tuple(-x for x in v) for v in pos]
    g2=[v for v in allr if sum(x*y for x,y in zip(v,h))>=2]
    rho2=[sum(v[i] for v in pos) for i in range(r)]      # 2*rho
    D=[{(0,)*r:1}]+[{} for _ in range(K)]
    for v in g2:
        for d in range(1,K+1):
            src=D[d-1]; dst=D[d]
            for m,c in list(src.items()):
                q=tuple(a+b for a,b in zip(m,v)); dst[q]=dst.get(q,0)+c
    den=1
    for v in pos: den*=sum(x*y for x,y in zip(v,rho2))
    out=[]
    for d in range(K+1):
        s=0
        for m,c in D[d].items():
            w=c
            mm=[2*a+b for a,b in zip(m,rho2)]
            for v in pos:
                w*=sum(x*y for x,y in zip(v,mm))
                if w==0: break
            s+=w
        assert s%den==0; out.append(s//den)
    return out
if __name__=='__main__':
    print(hseries('so',(2,2,1,1,1),4),'min so7: 1 21 168 825 3003')
    print(hseries('so',(2,2,2,2,1),4),'1 36 621 6776 53160')
    print(hseries('so',(3,2,2,1),4),'1 28 405 3976 29352')
    print(hseries('sp',(2,1,1),4),'C4/Z2: 1 10 35 84 165')
    for N in range(5,14):
        ns=[p for p in partitions(N) if ok('so',p) and not special('so',p)]
        print(N,[(''.join(map(str,p)),dimorb('so',p)//2) for p in ns])
