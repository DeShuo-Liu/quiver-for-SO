"""More rewritings.  A quiver of U nodes has an overall U(1) that decouples.  It can be removed at any U(1) node (box on the neighbour), at a U(2) node (which becomes
Sp(1); a U(2) with an adjoint becomes Sp(1) with an adjoint, i.e. with box 4 at a double edge) or halfway between two U(1) legs at one node (which become one SO(2)).
So a framed quiver is the same theory as the pair (tree T without boxes, lattice L of fluxes modulo the overall U(1)).  tkeys returns a canonical key for every such pair.
Two framed quivers with a common key have the same monopole formula, term by term."""
import itertools
from fractions import Fraction as F
from math import lcm,gcd
from cls import nbrs,normal,key,REV
EM={'-':(1,1),'=':(1,1),'>':(2,1),'<':(1,2),'>>':(3,1),'<<':(1,3)}
def hnf(M):
    """Hermite normal form of the integer row lattice"""
    M=[r[:] for r in M]; n=len(M[0]); row=0; out=[]
    for c in range(n):
        while True:
            P=[r for r in M if r[c]]
            if not P: break
            p=min(P,key=lambda r:abs(r[c])); done=True
            for r in M:
                if r is not p and r[c]:
                    q=r[c]//p[c]
                    for k in range(n): r[k]-=q*p[k]
                    if r[c]: done=False
            if done: break
        P=[r for r in M if r[c]]
        if P:
            p=P[0]; M=[r for r in M if r is not p and any(r)]
            if p[c]<0: p=[-x for x in p]
            for o in out:
                q=o[c]//p[c]
                for k in range(n): o[k]-=q*p[k]
            out.append(p)
        else: M=[r for r in M if any(r)]
    return tuple(map(tuple,out))
def orders(N,E):
    """canonical string of a tree and all node orders that give it"""
    nb=nbrs(len(N),E)
    def st(i,p):                                                              # (string, list of orders)
        K=sorted(((s+a,o) for s,j in nb[i] if j!=p for a,o in [st(j,i)]),key=lambda q:q[0]); S='('+'%s%d'%N[i][:2]+''.join(k for k,o in K)+')'
        G=[list(g) for _,g in itertools.groupby(K,key=lambda q:q[0])]; O=[[i]]
        for g in G:
            O=[o+[x for part in c for x in part] for o in O for pm in itertools.permutations(g) for c in itertools.product(*[q[1] for q in pm])]
        return S,O
    B=[st(i,-1) for i in range(len(N))]; m=min(b[0] for b in B); return m,[o for s,O in B if s==m for o in O]
def lattice(N,E,gens):
    """key of (T,L): N nodes (T,r), gens = list of dicts {(node,component): value}"""
    n=len(N); w=[None]*n; w[0]=F(1); st=[0]; nb=nbrs(n,E)
    while st:
        i=st.pop()
        for s,j in nb[i]:
            if w[j] is None: a,b=EM[s]; w[j]=w[i]*a/b; st.append(j)
    W=sum(w[i]*N[i][1] for i in range(n)); S,O=orders(N,E); best=None; V=[]
    for g in gens:
        t=sum(g.values(),F(0))/W; V.append({(i,a):F(g.get((i,a),0))-t*w[i] for i in range(n) for a in range(N[i][1])})
    den=1
    for v in V:
        for x in v.values(): den=lcm(den,x.denominator)
    for o in O:
        co=[(i,a) for i in o for a in range(N[i][1])]; h=hnf([[int(v[c]*den) for c in co] for v in V])
        if best is None or h<best: best=h
    return S,den,best
def tkeys(N,E,sh,box):
    N,E,sh=normal(N,E,sh); n=len(N); nb=nbrs(n,E); isu=lambda x:x[0] in 'ua' or x[:2]==('d',1); out=[]
    def base(skip):
        g=[{(i,a):F(1)} for i in range(n) if i not in skip for a in range(N[i][1])]; return g
    def shifts(emb):
        r=[]
        for s in sh:
            if any(s):
                v={}
                for i in range(n):
                    if s[i]: v.update(emb.get(i) or {(i,a):F(1,2) for a in range(N[i][1])})
                r.append(v)
        return r
    ub=[i for i,x in enumerate(N) if x[2]]; hd=[i for i,x in enumerate(N) if x[0]=='d']; cc=[i for i,x in enumerate(N) if x[0]=='c']
    U=lambda x:('a' if x[0]=='a' else 'u',x[1])
    # SO(2) nodes that have a U neighbour are genuine SO(2) nodes: they need a fork
    gen=[i for i in hd if any(N[j][0] in 'ua' for s,j in nb[i])]
    if all(isu(x) for x in N) and not gen and len(ub)==1:                      # removed at a U(1) node
        i=ub[0]; f=N[i][2]; half=any(s[i] for s in sh)
        for s in {1:('-','<','<<'),2:('=','>'),3:('>>',)}.get(f,()):
            if half and s!='>': continue
            M=[U(x) for x in N]+[('u',1)]; out.append(lattice(M,list(E)+[(i,n,s)],base(())+shifts({})))
    if all(isu(x) for i,x in enumerate(N) if i not in cc) and len(cc)==1 and N[cc[0]][1]==1 and not gen and (not ub or ub==cc):
        c=cc[0]; f=N[c][2]; hf={(c,0):F(1,2),(c,1):F(-1,2)}; forms=[]
        if f in (0,4): forms.append((f,E,[]))
        if f in (2,4) and not any(s[c] for s in sh) and all(s=='-' for s,j in nb[c]):      # rewriting (b) of cls.py, undone: Sp(1)[2] - X is a long Sp(1) => X with a half-odd copy
            forms.append((2*f-4,[(i,j,'>' if i==c else '<' if j==c else s) for i,j,s in E],[hf]))
        for b,e,more in forms:
            M=[U(x) for x in N]; M[c]=('a' if b else 'u',2); g=base((c,))+[{(c,0):F(1),(c,1):F(-1)}]+more
            out.append(lattice(M,e,g+shifts({c:hf})))
    if len(gen)==1 and all(isu(x) for x in N) and not ub and len(nb[gen[0]])==1:
        i=gen[0]; s,j=nb[i][0]; M=[U(x) for x in N]+[('u',1)]; g=base((i,))+[{(i,0):F(1),(n,0):F(-1)}]
        out.append(lattice(M,list(E)+[(n,j,s)],g+shifts({i:{(i,0):F(1,2),(n,0):F(-1,2)}})))
    return out
def abelian(N,E,sh):
    """key of an abelian quiver: the lattice of the integer charges of its hypermultiplets, up to signed permutations"""
    if any(x[1]>1 or x[0] in 'ca' for x in N): return None
    n=len(N); H=[]
    for i,x in enumerate(N):
        for _ in range(x[2]): H.append({i:1})
    if any(x[0]=='d' and x[2] for x in N): return None                        # f half-hypers of SO(2): f/2 hypermultiplets, not needed here
    for i,j,s in E:
        a,b=EM[s]; so='d' in (N[i][0],N[j][0]) or False
        for sg in ((1,-1) if so else (-1,)): H+= [{i:a,j:sg*b}]*(2 if s=='=' else 1)
    g=[[F(int(k==i)) for k in range(n)] for i in range(n)]+[[F(v,2) for v in s] for s in sh if any(s)]
    V=[[sum(h.get(k,0)*v[k] for k in range(n)) for h in H] for v in g]
    if any(x.denominator>1 for v in V for x in v) or len(H)>4: return None
    best=None
    for p in itertools.permutations(range(len(H))):
        for sg in itertools.product((1,-1),repeat=len(H)-1):
            sg=(1,)+sg; h=hnf([[int(v[k])*q for k,q in zip(p,sg)] for v in V])
            if best is None or h<best: best=h
    return 'ab',len(H),best
class Classes2:
    def __init__(s): s.par={}; s.mem={}
    def find(s,x):
        s.par.setdefault(x,x)
        while s.par[x]!=x: x=s.par[x]
        return x
    def add(s,name,N,E,sh,info=None):
        n,e,h=normal(N,E,sh); k=(name,key(n,e,h)); s.par.setdefault(k,k); s.mem.setdefault(k,[]).append((n,e,h,info))
        if len(s.mem[k])>1: return
        for t in tkeys(n,e,h,info): a,b=s.find(k),s.find((name,'T'+repr(t))); s.par[a]=b
        t=abelian(n,e,h)
        if t: a,b=s.find(k),s.find((name,'A'+repr(t))); s.par[a]=b
    def classes(s):
        from collections import defaultdict
        out=defaultdict(list)
        for k,L in s.mem.items(): out[s.find(k)]+=L
        r=defaultdict(list)
        for k,L in out.items(): r[k[0]].append(L)
        return r
if __name__=='__main__':
    u=lambda r,f=0:('u',r,f); d=lambda r,f=0:('d',r,f); c=lambda r,f=0:('c',r,f); a=lambda r,f=0:('a',r,f); ch=lambda *s:[(i,i+1,x) for i,x in enumerate(s)]
    z=lambda n:[(0,)*n]
    K=lambda *q:set(tkeys(*q))
    A=K([u(2,1),u(3),u(2),u(1)],[(0,1,'<'),(1,2,'-'),(2,3,'-')],z(4),None); B=K([u(2,1),u(3),u(2),u(1)],[(0,1,'-'),(1,2,'>'),(2,3,'<')],z(4),None); print('so9 (2^4,1): the two integer U quivers are one theory:',bool(A&B))
    A=K([u(1),u(2,1),u(1)],ch('-','>'),z(3),None); B=K([d(1),u(2),u(1)],ch('-','>'),[(0,0,0),(1,1,0)],None); print('so7 (2^2,1^3):',bool(A&B))
    A=K([a(2,1),u(1)],ch('-'),z(2),None); B=K([a(2),d(1)],ch('-'),[(0,0),(1,1)],None); C=K([d(1),c(1,4),d(1)],ch('-','-'),[(0,0,0),(1,1,1)],'box'); print('so5 (3,1^2):',bool(A&B),bool(A&C),bool(B&C))
    A=K([d(1),c(1,2),d(1)],ch('-','-'),z(3),None); B=K([u(2,2),u(1)],ch('>'),[(0,0),(1,0)],'box'); print('so6 (2^2,1^2):',bool(A&B))
    print(abelian([d(1),d(1)],ch('-'),z(2))==abelian([u(1),u(1,1)],ch('>'),z(2)),abelian([u(1,1),u(1),u(1,1)],ch('-','-'),z(3))==abelian([d(1),d(1),d(1)],ch('-','-'),[(0,0,0),(1,1,1)]))
