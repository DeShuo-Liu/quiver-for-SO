"""Formulas with named fluxes, for replacing whole tails.
F: V = list of names, T = list of (form {name:coef}, coefficient in 2Delta, root flag), G = lattice generators {name:value}"""
import math
from fractions import Fraction as Fr
from normal_form import nodes,edges,copies,KP,hnf,key
from moves import prim
def add(a,b,s=1):
    c=dict(a)
    for k,v in b.items(): c[k]=c.get(k,0)+s*v
    return {k:v for k,v in c.items() if v}
def sc(a,s): return {k:v*s for k,v in a.items() if v*s}
def canon(a):
    k=sorted(a); s=1 if a[k[0]]>0 else -1
    return tuple((x,Fr(a[x]*s)) for x in k)
class F:
    def __init__(s,V,T,G,N=None): s.V=list(V); s.T=T; s.G=G; s.N=N or {}
    def theory(s):
        den=1
        for g in s.G:
            for v in g.values(): den=den*Fr(v).denominator//math.gcd(den,Fr(v).denominator)
        rows=[[int(Fr(g.get(a,0))*den) for a in s.V] for g in s.G]
        B=hnf(rows); D=len(s.V); assert len(B)==D; H={}
        for f,c,r in s.T:
            w=[sum(Fr(f.get(a,0))*b for a,b in zip(s.V,row))/den for row in B]
            p,k=prim(w)
            if p is None: continue
            h=H.setdefault(p,[0,0]); h[0]+=c*k; h[1]|=r
        out={}
        for w,(c,r) in H.items():
            c=Fr(c)
            if c or r:
                assert c.denominator==1,(w,c); out[w]=(int(c),r)
        return D,out
def flux(i,N): return ['m%d_%d'%(i,a) for a in range(N[i][1])]
def quiver(q):
    N=nodes(q['nodes']); E=edges(q['edges']); C=copies(q['copies']); V=[x for i in range(len(N)) for x in flux(i,N)]; T=[]
    for i,(t,r,f) in enumerate(N):
        x=flux(i,N)
        for a in range(r):
            for b in range(a+1,r):
                T.append(({x[a]:1,x[b]:-1},0 if t in 'ae' else -2,1))
                if t not in 'ua': T.append(({x[a]:1,x[b]:1},0 if t=='e' else -2,1))
            if t in 'ce': T.append(({x[a]:2},-2,1))
            if t=='b': T.append(({x[a]:1},-2,1))
            if f: T.append(({x[a]:1},f,0))
    for i,j,s in E:
        a,b,c=KP[s]; uu=N[i][0] in 'ua' and N[j][0] in 'ua'
        for x in flux(i,N):
            for y in flux(j,N):
                T.append(({x:a,y:-b},c,0))
                if not uu: T.append(({x:a,y:b},c,0))
        if N[i][0]=='b': T+=[({y:b},c,0) for y in flux(j,N)]
        if N[j][0]=='b': T+=[({x:a},c,0) for x in flux(i,N)]
    G=[{x:1} for x in V]+[{x:Fr(s,2) for i,s in enumerate(c) if s for x in flux(i,N)} for c in C if any(c)]
    ev=q.get('even')
    if ev is not None: raise ValueError('even')
    return F(V,T,G,{'nodes':N,'edges':E})
def collect(T):
    """adds up equal forms"""
    d={}
    for f,c,r in T:
        if not f: continue
        k=canon(f); h=d.setdefault(k,[0,0]); h[0]+=c; h[1]|=r
    return d
def replace(fm,old,expect,new,newT,shift):
    """takes out the fluxes `old`; expect = all terms that involve them (checked); puts in the fluxes `new` with terms newT; every new flux is = shift (a form in the remaining fluxes) mod Z"""
    A=collect([t for t in fm.T if any(k in old for k in t[0])]); 
    B=collect([t for t in expect if any(k in old for k in t[0])])
    A={k:v for k,v in A.items() if v[0] or v[1]}; B={k:v for k,v in B.items() if v[0] or v[1]}
    if A!=B: return None
    rest=[t for t in fm.T if not any(k in old for k in t[0])]; V=[v for v in fm.V if v not in old]+list(new)
    ev=lambda g: sum(Fr(c)*Fr(g.get(k,0)) for k,c in shift.items())
    G=[]
    for g in fm.G:
        h={k:v for k,v in g.items() if k not in old}
        if not h: continue
        e=ev(h); h.update({x:e for x in new}); G.append(h)
    G+=[{x:1} for x in new]
    return F(V,rest+newT,G,fm.N)
def spin(n): h=Fr(1,2); return [add(add(sc(n[0],h*a),sc(n[1],h*b)),sc(n[2],h*c)) for a,b,c in ((1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1))]
def tailA(fm,p,q,r,y,tag,chir=1):
    """SO(2)_p - Sp(1)_q - SO(4)_r - Sp(2)_y - [n1,n2,n3]   ->   U(1) - U(2) - U(3) - [lambda(n)]"""
    fl=[]
    for f,c,_ in fm.T:
        if y[0] in f and not any(k in f for k in r+[y[1]]) and not (abs(f[y[0]])==2 and len(f)==1):
            if abs(f[y[0]])!=1: return None
            g=sc(f,1 if f[y[0]]>0 else -1); g.pop(y[0]); fl+=[g]*c
    used=[]; L=list(fl); ns=[]
    while L:
        g=L.pop(); m=sc(g,-1)
        if m in L: L.remove(m); ns.append(g)
        elif not g:
            return None
        else: return None
    if len(ns)!=3 or any(k in [p,q]+list(r)+list(y) for g in ns for k in g): return None
    if chir<0: ns[2]=sc(ns[2],-1)
    Y=[{v:1} for v in y]; R=[{v:1} for v in r]; P={p:1}; Q={q:1}; exp=[(add(P,Q),1,0),(add(P,Q,-1),1,0),({q:2},-2,1),({r[0]:1,r[1]:1},-2,1),({r[0]:1,r[1]:-1},-2,1),({y[0]:1,y[1]:1},-2,1),({y[0]:1,y[1]:-1},-2,1),({y[0]:2},-2,1),({y[1]:2},-2,1)]
    for a in R:
        for s in (1,-1):
            exp.append((add(a,Q,s),1,0))
            for b in Y: exp.append((add(a,b,s),1,0))
    for b in Y:
        for n in ns:
            for s in (1,-1): exp.append((add(b,n,s),1,0))
    lam=spin(ns); f=[tag+'f%d'%i for i in range(3)]; g=[tag+'g%d'%i for i in range(2)]; h=tag+'h'; new=f+g+[h]; T=[]
    for i in range(3):
        for l in lam: T.append((add({f[i]:1},l,-1),1,0))
        for j in range(i): T.append(({f[i]:1,f[j]:-1},-2,1))
        for x in g: T.append(({f[i]:1,x:-1},1,0))
    T.append(({g[0]:1,g[1]:-1},-2,1)); T+=[({x:1,h:-1},1,0) for x in g]
    return replace(fm,[p,q]+r+y,exp,new,T,lam[0])
def tails6(fm):
    """all places where tailA applies, found from the nodes of the quiver"""
    N,E=fm.N['nodes'],fm.N['edges']; out=[]; nb={i:[] for i in range(len(N))}
    for i,j,s in E: nb[i].append((j,s)); nb[j].append((i,s))
    for i,(T,r,f) in enumerate(N):
        if (T,r)!=('c',2): continue
        for j,_ in nb[i]:
            if N[j][:2]!=('d',2): continue
            for k,_ in nb[j]:
                if k==i or N[k][:2]!=('c',1): continue
                for l,_ in nb[k]:
                    if l==j or N[l][:2]!=('d',1): continue
                    fl=lambda a: flux(a,N)
                    if all(v in fm.V for a in (l,k,j,i) for v in fl(a)): out.append((fl(l)[0],fl(k)[0],fl(j),fl(i)))
    return out
