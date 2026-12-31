"""Are two quivers the same up to a linear change of the fluxes?  A quiver is given by its hypermultiplet weights and roots (linear forms on the space of all fluxes, up to sign, with multiplicity) and by the
lattice of the fluxes that are summed.  Two quivers have the same monopole formula, term by term, if a linear map takes weights to weights, roots to roots and lattice to lattice.
theory(N,E,sh): nodes (T,r,f), edges (i,j,s), list of the summed copies.   same(a,b): True or False.   classes(list): groups of equal quivers"""
import sys,itertools
from fractions import Fraction as F
from collections import Counter
from math import lcm
KD={'-':(1,1,1),'=':(1,1,2),'>':(2,1,1),'<':(1,2,1),'R':(2,1,2),'L':(1,2,2),'2>':(2,1,2),'2<':(1,2,2),'Q':(1,1,4),'T':(1,1,3),'>>':(3,1,1),'<<':(1,3,1),'>>>':(4,1,1),'<<<':(1,4,1)}
def inv(A):
    n=len(A); M=[list(map(F,r))+[F(int(i==j)) for j in range(n)] for i,r in enumerate(A)]
    for c in range(n):
        p=next((r for r in range(c,n) if M[r][c]),None)
        if p is None: return None
        M[c],M[p]=M[p],M[c]; x=M[c][c]; M[c]=[y/x for y in M[c]]
        for r in range(n):
            if r!=c and M[r][c]: x=M[r][c]; M[r]=[a-x*b for a,b in zip(M[r],M[c])]
    return [r[n:] for r in M]
def hnf(M):
    M=[r[:] for r in M if any(r)]; n=len(M[0]); out=[]
    for c in range(n):
        while True:
            P=[r for r in M if r[c]]
            if len(P)<=1: break
            p=min(P,key=lambda r:abs(r[c]))
            for r in P:
                if r is not p: q=r[c]//p[c]; r[:]=[a-q*b for a,b in zip(r,p)]
        if P:
            p=P[0]; M=[r for r in M if r is not p]
            if p[c]<0: p=[-x for x in p]
            for o in out: q=o[c]//p[c]; o[:]=[a-q*b for a,b in zip(o,p)]
            out.append(p)
        M=[r for r in M if any(r)]
    return tuple(map(tuple,out))
def sg(v):
    for x in v:
        if x: return tuple(v) if x>0 else tuple(-y for y in v)
    return tuple(v)
class Th: pass
def theory(N,E,sh):
    idx={}; 
    for i,x in enumerate(N):
        for a in range(x[1]): idx[i,a]=len(idx)
    D=len(idx); W=Counter(); R=Counter()
    def f(*t):
        v=[0]*D
        for i,a,c in t: v[idx[i,a]]+=c
        return sg(v)
    for i,x in enumerate(N):
        T,r,b=x[:3]
        for a in range(r):
            if b: W[f((i,a,1))]+=b
            if T in 'ce': R[f((i,a,2))]+=1
            if T=='b': R[f((i,a,1))]+=1
            for c in range(a+1,r):
                R[f((i,a,1),(i,c,-1))]+=1
                if T not in 'ua': R[f((i,a,1),(i,c,1))]+=1
                if T in 'eah': W[f((i,a,1),(i,c,-1))]+=2          # one hypermultiplet in the antisymmetric or adjoint representation: every weight twice in 2 Delta
                if T in 'eh': W[f((i,a,1),(i,c,1))]+=2
    for e in E:
        i,j=e[:2]; ka,kb,m=KD[e[2]] if len(e)==3 else e[2:]
        uu=N[i][0] in 'ua' and N[j][0] in 'ua'
        for a in range(N[i][1]):
            for c in range(N[j][1]):
                W[f((i,a,ka),(j,c,-kb))]+=m
                if not uu: W[f((i,a,ka),(j,c,kb))]+=m
    # 2 Delta is the sum over directions d of (weights - 2 roots) |d.m|: one vector for every direction with a nonzero coefficient, coloured by its sign and by whether d is a root
    W.pop(tuple([0]*D),None); Z={}
    def add(v,n):
        p=next(x for x in v if x); d=tuple(F(x)/p for x in v); Z[d]=Z.get(d,0)+n*p
    for v,n in W.items(): add(v,n)
    RD=set()
    for v in R: p=next(x for x in v if x); RD.add(tuple(F(x)/p for x in v)); add(v,-2)
    W=Counter(); 
    for d,c in Z.items():
        if c: W[tuple(int(x*abs(c)) for x in d)]=(1 if c>0 else 2)+(4 if d in RD else 0)
    t=Th(); t.D=D; t.W=W; t.R={d:1 for d in RD}
    gens=[[int(k==l) for k in range(D)] for l in range(D)]; H=[]
    for s in sh:
        if any(s): H.append([F(1,2) if s[i] else F(0) for i in range(len(N)) for a in range(N[i][1])])
    t.L=[[F(x) for x in g] for g in gens]+H; w=list(W); t.w=w
    G=[[F(sum(v[i]*v[j] for v in w)) for j in range(D)] for i in range(D)]; Gi=inv(G); t.ok=Gi is not None
    if not t.ok: return t
    t.Gi=Gi; mu=lambda v:[sum(Gi[i][j]*v[j] for j in range(D) if v[j]) for i in range(D)]; t.dual={v:mu(v) for v in w}
    dot=lambda u,v: sum(a*b for a,b in zip(u,t.dual[v]) if a); t.dot=dot
    t.sig={v:(W[v],dot(v,v),tuple(sorted(Counter((W[u],abs(dot(u,v))) for u in w).items()))) for v in w}
    t.inv=(D,tuple(sorted(Counter(t.sig.values()).items())),len(RD))
    # basis of rows, rare ones first
    cnt=Counter(t.sig.values()); B=[]; M=[]
    def rank_add(v):
        v=[F(x) for x in v]
        for p,r in M:
            if v[p]: q=v[p]; v=[a-q*b for a,b in zip(v,r)]
        p=next((k for k,x in enumerate(v) if x),None)
        if p is None: return False
        q=v[p]; v=[x/q for x in v]; M.append((p,v)); return True
    left=sorted(w,key=lambda v:(cnt[t.sig[v]],v))
    while len(B)<D:                                                     # prefer rows that are not orthogonal to the earlier ones
        c=next((v for v in left if any(dot(v,u) for u in B) and rank_add(v)),None) if B else None
        if c is None: c=next(v for v in left if rank_add(v))
        B.append(c); left.remove(c)
    t.B=B; return t
def latkey(L): 
    d=1
    for r in L:
        for x in r: d=lcm(d,F(x).denominator)
    return d,hnf([[int(x*d) for x in r] for r in L])
def same(a,b):
    if not(a.ok and b.ok) or a.inv!=b.inv: return False
    D=a.D; im=[]; Binv=inv([list(v) for v in a.B]); La=[ [sum(F(v[k])*m[k] for k in range(D)) for v in a.B] for m in a.L ]        # lattice of a in the coordinates given by the basis rows
    keyA=latkey(La); by={}
    for v in b.w: by.setdefault(b.sig[v],[]).append(v)
    # every form of a in terms of the basis rows
    co=lambda v:[sum(F(v[i])*Binv[i][k] for i in range(D)) for k in range(D)]
    cW=[(co(v),n) for v,n in a.W.items()]; cR=[(co(v),n) for v,n in a.R.items()]; ga=[[a.dot(u,v) for v in a.B] for u in a.B]
    def fin():
        for c,n in cW:
            v=[sum(c[k]*im[k][i] for k in range(D) if c[k]) for i in range(D)]
            if any(x.denominator!=1 for x in map(F,v)) or b.W.get(sg([int(x) for x in v]))!=n: return False
        for c,n in cR:
            v=[sum(c[k]*im[k][i] for k in range(D) if c[k]) for i in range(D)]; p=next(x for x in v if x)
            if tuple(F(x)/p for x in v) not in b.R: return False
        return latkey([[sum(F(v[k])*m[k] for k in range(D)) for v in im] for m in b.L])==keyA
    def rec(k):
        if k==D: return fin()
        for v in by.get(a.sig[a.B[k]],()):
            for s in ((1,-1) if any(ga[k][:k]) else (1,)):
                u=[s*x for x in v]
                if all(b.dot(u,sg(im[l]))*(1 if sg(im[l])==tuple(im[l]) else -1)==ga[k][l] for l in range(k)) and tuple(map(abs,u)) is not None:
                    im.append(tuple(u))
                    if rec(k+1): return True
                    im.pop()
        return False
    return rec(0)
def classes(Q,key=lambda q:q):
    """Q: list of objects, key(q)=(N,E,sh)"""
    C=[]
    for q in Q:
        t=theory(*key(q))
        for c in C:
            if same(c[0],t): c[1].append(q); break
        else: C.append((t,[q]))
    return [c[1] for c in C]
if __name__=='__main__':
    import re
    def rd(l):
        w=[x.strip() for x in l.split('|')]; N=[(m[1],int(m[2]),int(m[3] or 0)) for m in (re.match(r'([a-zA-Z])(\d+)(?:\[(\d+)\])?$',x) for x in w[1].split())]
        E=[(int(m[1]),int(m[3]),m[2]) for m in (re.match(r'(\d+)(\D+)(\d+)$',x) for x in w[2].split())]; return w[0],N,E,[tuple(map(int,s)) for s in w[3].split()]
    G={}
    for f in sys.argv[1:]:
        for l in open(f):
            if l.count('|')>=3 and l.startswith('sp'): x=rd(l); G.setdefault(x[0],{})[l.strip()]=x[1:]
    for k in sorted(G):
        c=classes(list(G[k].items()),key=lambda q:q[1]); print(k,len(G[k]),'matches,',len(c),'classes')
        for x in c: print('    ',len(x),min((q[0] for q in x),key=len))
