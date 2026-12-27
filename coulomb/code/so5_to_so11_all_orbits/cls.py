"""Classes of quivers: two quivers are in one class if they differ by a rewriting that does not change the monopole formula.
  (a) U(1) = SO(2) if no U node is a neighbour
  (b) a rank-one node all of whose edges are long, with an independent half-odd copy: its flux m in Z/2 is n = 2m in Z, so U(1) => X is U(1) - X and Sp(1)[f] => X is Sp(1)[f/2+2] - X
  (c) a quiver of U nodes: the overall U(1) can be removed at any U(1) node (which becomes a box) or at any U(2) node (which becomes Sp(1), with one half-odd copy on all nodes)
A quiver is (N, E, sh): nodes (T,r,f), edges (i,j,s), list of shift vectors (0/1 per node) that form a group."""
from collections import defaultdict
REV={'-':'-','=':'=','>':'<','<':'>','>>':'<<','<<':'>>'}
def nbrs(n,E):
    nb=[[] for _ in range(n)]
    for i,j,s in E: nb[i].append((s,j)); nb[j].append((REV[s],i))
    return nb
def normal(N,E,sh):
    N=[list(x) for x in N]; E=[list(e) for e in E]; sh=[tuple(s) for s in sh]
    while True:
        nb=nbrs(len(N),E); done=True
        for i,(T,r,f) in enumerate(N):
            if r==1 and T in 'udc' and nb[i] and all(s=='>' for s,j in nb[i]):
                e=tuple(int(k==i) for k in range(len(N)))
                if e not in sh or (T=='c' and f%2): continue
                if f%2: continue
                N[i][2]=f//2+2 if T=='c' else f//2
                for x in E:
                    if i in x[:2]: x[2]='-'
                sh=sorted({tuple(0 if k==i else v for k,v in enumerate(s)) for s in sh}); done=False; break
        if done: break
    nb=nbrs(len(N),E)
    for i,x in enumerate(N):
        if x[0]=='u' and x[1]==1 and not any(N[j][0] in 'ua' for s,j in nb[i]): x[0]='d'
    return [tuple(x) for x in N],[tuple(e) for e in E],sorted(sh)
def key(N,E,sh):
    nb=nbrs(len(N),E); n=len(N)
    def st(i,p,lab): return '(%s%d.%d%s'%(N[i]+(lab[i],))+''.join(sorted(s+st(j,i,lab) for s,j in nb[i] if j!=p))+')'
    def best(lab): return min(st(i,-1,lab) for i in range(n))
    H=[s for s in sh if any(s)]
    if not H: return best(['']*n)
    # canonical labelling by the group of copies: smallest string over orderings of a generating set
    import itertools
    k=len(H)
    if k==1: return best([str(x) for x in H[0]])
    gens=[]; span={tuple([0]*n)}
    r=0
    while 2**r<len(sh): r+=1
    out=None
    for g in itertools.permutations(H,r):
        sp={tuple([0]*n)}
        for x in g: sp|={tuple((a+b)%2 for a,b in zip(x,y)) for y in sp}
        if len(sp)!=len(sh): continue
        s=best([''.join(str(x[i]) for x in g) for i in range(n)])
        if out is None or s<out: out=s
    return out
def unframe(N,E,sh):
    """all U-type quivers with an overall U(1): list of (nodes without boxes, edges) before the U(1) is removed, or None"""
    ty=[x[0] for x in N]; nb=nbrs(len(N),E); H=[s for s in sh if any(s)]
    isu=lambda x: x[0] in 'ua' or (x[0]=='d' and x[1]==1)
    if all(isu(x) for x in N) and not H and sum(x[2]>0 for x in N)==1:
        i=next(i for i,x in enumerate(N) if x[2]>0); T,r,f=N[i]; M=[('u' if t=='d' else t,a,0) for t,a,b in N]; out=[]
        for s,m in (('-',1),('=',2),('>',2),('>>',3)):
            if m==f: out.append((M+[('u',1,0)],list(E)+[(i,len(N),s)]))
        return out
    if all(isu(x) for x in N) and len(H)==1 and sum(x[2]>0 for x in N)==1:
        i=next(i for i,x in enumerate(N) if x[2]>0); T,r,f=N[i]                    # box 2 = flavour at the end of a double edge: a short U(1) with flux 0, all nodes at the long level half-odd
        if f==2 and H[0][i]:
            lev=[None]*len(N); lev[i]=0; st=[i]
            while st:
                a=st.pop()
                for s,j in nb[a]:
                    if lev[j] is None: lev[j]=lev[a]+{'-':0,'=':0,'>':1,'<':-1}.get(s,9); st.append(j)
            if all((l==0)==bool(h) and l in (0,1) for l,h in zip(lev,H[0])): return [([('u' if t=='d' else t,a,0) for t,a,b in N]+[('u',1,0)],list(E)+[(i,len(N),'>')])]
    c=[i for i,x in enumerate(N) if x[0]=='c' and x[1]==1]
    if len(c)==1 and all(isu(x) for i,x in enumerate(N) if i!=c[0]) and all(x[2]==0 for x in N) and len(H)==1 and H[0][c[0]]:
        # SU(2) node: all nodes that are not at the short side are shifted
        if any(s in ('<','<<') for s,j in nb[c[0]]): return None
        M=[('u',2,0) if i==c[0] else ('u' if t=='d' else t,a,0) for i,(t,a,b) in enumerate(N)]
        return [(M,list(E))]
    return None
class Classes:
    def __init__(s): s.par={}; s.mem=defaultdict(list)
    def find(s,x):
        s.par.setdefault(x,x)
        while s.par[x]!=x: x=s.par[x]
        return x
    def add(s,name,N,E,sh,info=None):
        n,e,h=normal(N,E,sh); k=(name,key(n,e,h)); s.par.setdefault(k,k); s.mem[k].append((n,e,h,info))
        for q in unframe(n,e,h) or []:
            u=(name,'U'+key(q[0],q[1],[tuple([0]*len(q[0]))])); a,b=s.find(k),s.find(u); s.par[a]=b
    def classes(s):
        out=defaultdict(list)
        for k,L in s.mem.items(): out[s.find(k)]+=L
        r=defaultdict(list)
        for k,L in out.items(): r[k[0]].append(L)
        return r
def rate(q):
    """smaller is nicer: alternating SO and Sp nodes first, then few double edges"""
    N,E,sh=q[:3]; so=lambda x:x[0] in 'db'; same=sum(1 for i,j,s in E if (so(N[i])==so(N[j])) and not {'u','a'}&{N[i][0],N[j][0]} and not (N[i][:2]==('d',1) and N[j][:2]==('d',1)))
    return (len(sh)>1,sum(s not in '-=' for _,_,s in E),same,sum(s=='=' for _,_,s in E),len(N))
