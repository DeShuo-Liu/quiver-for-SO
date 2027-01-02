"""Local pieces with named fluxes: build the terms of a small quiver with background fluxes, and swap one piece for another inside a formula"""
from fractions import Fraction as Fr
from flevel import F,add,sc,collect,replace,quiver,flux,spin
from normal_form import KP
H=Fr(1,2)
def names(a,r): return ['%s_%d'%(a,i) for i in range(r)]
def piece(nd,ed,bg):
    """nd: {name:(type,rank,box)}, ed: [(a,b,symbol)], bg: {name:(kind,[forms])}, kind u (unitary), o (+- pairs), b (+- pairs and a zero weight)"""
    T=[]; fx={}; kind={}
    for a,(t,r,f) in nd.items():
        x=[{v:1} for v in names(a,r)]; fx[a]=x; kind[a]='u' if t in 'ua' else 'b' if t=='b' else 'o'
        for i in range(r):
            for j in range(i+1,r):
                T.append((add(x[i],x[j],-1),0 if t in 'ae' else -2,1))
                if t not in 'ua': T.append((add(x[i],x[j]),0 if t=='e' else -2,1))
            if t in 'ce': T.append((sc(x[i],2),-2,1))
            if t=='b': T.append((x[i],-2,1))
            if f: T.append((x[i],f,0))
    for a,(k,L) in bg.items(): fx[a]=list(L); kind[a]=k
    for a,b,s in ed:
        p,q,c=KP[s]
        for x in fx[a]:
            for y in fx[b]:
                T.append((add(sc(x,p),sc(y,q),-1),c,0))
                if not (kind[a]=='u' and kind[b]=='u'): T.append((add(sc(x,p),sc(y,q)),c,0))
        if kind[a]=='b': T+=[(sc(y,q),c,0) for y in fx[b]]
        if kind[b]=='b': T+=[(sc(x,p),c,0) for x in fx[a]]
    return T
def swap(fm,ren,old,oe,new,ne,bg,shift,classes=False):
    """ren: names of the old piece -> names in fm (lists); shift: {new node: form}, every flux of the node = form mod Z; classes: add the lattice vector with all new fluxes half-odd"""
    R={}
    for a,L in ren.items():
        for v,w in zip(names(a,len(L)),L): R[v]=w
    T=[({R.get(k,k):v for k,v in f.items()},c,r) for f,c,r in piece(old,oe,bg)]
    oldv=[w for L in ren.values() for w in L]
    A=collect([t for t in fm.T if any(k in oldv for k in t[0])]); B=collect([t for t in T if any(k in oldv for k in t[0])])
    A={k:v for k,v in A.items() if v[0] or v[1]}; B={k:v for k,v in B.items() if v[0] or v[1]}
    if A!=B:
        d=set(map(str,A.items()))^set(map(str,B.items())); raise ValueError('pattern not found: %s'%list(d)[:4])
    nv=[v for a,(t,r,f) in new.items() for v in names(a,r)]; rest=[t for t in fm.T if not any(k in oldv for k in t[0])]
    ev=lambda s,g: sum(Fr(c)*Fr(g.get(k,0)) for k,c in s.items()); G=[]
    for g in fm.G:
        h={k:v for k,v in g.items() if k not in oldv}
        if not h: continue
        h.update({v:ev(shift.get(a,{}),h0) for a,(t,r,f) in new.items() for v in names(a,r) for h0 in [dict(h)]}); G.append(h)
    G+=[{v:1} for v in nv]
    if classes is True: G.append({v:H for v in nv})
    elif classes: G.append({v:H for a in classes for v in names(a,new[a][1])})
    Tn=[t for t in piece(new,ne,bg) if any(k in nv for k in t[0])]
    return F([v for v in fm.V if v not in oldv]+nv,rest+Tn,G,fm.N)
# ---------- the tail T[SO(6)] and its unitary form
T6=lambda a='': ({a+'p':('d',1,0),a+'q':('c',1,0),a+'r':('d',2,0),a+'y':('c',2,0)},[(a+'p',a+'q','-'),(a+'q',a+'r','-'),(a+'r',a+'y','-')])
U4=lambda a='': ({a+'h':('u',1,0),a+'g':('u',2,0),a+'f':('u',3,0)},[(a+'h',a+'g','-'),(a+'g',a+'f','-')])
def A1(fm,ren,n,tag='',chir=1):
    """ren: p,q,r,y -> flux names; n: three forms"""
    o,oe=T6(); w,we=U4(tag); n=[n[0],n[1],sc(n[2],chir)]; lam=spin(n)
    return swap(fm,ren,o,oe+[('y','N','-')],w,we+[(tag+'f','L','-')],{'N':('o',n),'L':('u',lam)},{a:lam[0] for a in w})
