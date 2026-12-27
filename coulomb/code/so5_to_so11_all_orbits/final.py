"""search/matches.txt -> classes of quivers up to rewritings (cls.py, cls2.py) -> one form for each class, with its lattice                          -> classes.json, classes.txt"""
import json,os,itertools
import paths
from cls import nbrs
from cls2 import Classes2
from copies import allowed                                                   # ../fine_fluxes
from quivers import nodes,edges,copies,snodes,sedges,scopies
H=os.path.dirname(os.path.abspath(__file__))
def name_key(n): a,b=n[2:].split('_'); return int(a),[-int(x) for x in b.split('.')]
W={'-':1,'=':2,'>':1,'<':2,'>>':1,'<<':3}      # zero weight of an SO(2r+1) node seen by the neighbour: s is the edge symbol from the SO(2r+1) node to the neighbour
def isT(x): return 'S' if x[0] in 'db' else 'C' if x[0]=='c' else 'U'
def same(N,E):
    """ordinary edges between two SO or two Sp nodes (SO(2)-SO(2) is an ordinary abelian edge)"""
    return sum(1 for i,j,s in E if s in '-=' and isT(N[i])==isT(N[j])!='U' and not (N[i][:2]==('d',1) and N[j][:2]==('d',1)))
def odd_forms(N,E,sh):
    """all forms with some Sp(r) nodes written as SO(2r+1)"""
    nb=nbrs(len(N),E); C=[i for i,x in enumerate(N) if x[0]=='c' and x[2]>=2 and not any(s[i] for s in sh)]; out=[]
    for k in range(len(C)+1):
        for S in itertools.combinations(C,k):
            f=[x[2] for x in N]
            for i in S:
                f[i]-=2
                for s,j in nb[i]: f[j]-=W[s]
            if min(f)<0: continue
            # neighbours that are half-odd must not lose an ordinary box: they have none
            out.append([('b' if i in S else x[0],x[1],f[i]) for i,x in enumerate(N)])
    return out
def ncop(N,E,sh,box):
    b={i:2 for i in range(len(N)) if any(s[i] for s in sh) and N[i][2]} if box else {}
    a=allowed([tuple(x) for x in N],[(i,j,s) for i,j,s in E],b)
    return None if a is None else len(a)
def rate(N,E,sh,box):
    typ=len({isT(x) for x in N})
    return (bool(box),len(sh)>1,sum(s not in '-=' for _,_,s in E),same(N,E),sum(s=='=' for _,_,s in E)+sum(x[0]=='a' for x in N),sum(x[0]=='c' and x[1]==1 for x in N) if any(isT(x)=='U' and x[1]>1 for x in N) else 0,sum(x[0]=='b' for x in N),len(sh),len(N))
def best(L):
    B=None
    for N,E,sh,box in L:
        for M in odd_forms(N,E,sh):
            r=rate(M,E,sh,box)
            if B is None or r<B[0]: B=(r,M,E,sh,box)
    return B[1:]
def collect(file):
    C=Classes2()
    for l in open(file):
        w=[x.strip() for x in l.split('|')]; C.add(w[0],nodes(w[1]),edges(w[2]),copies(w[3]),'box' if len(w)>4 else None)
    return C.classes()
NM={'d':lambda r:'SO(%d)'%(2*r),'b':lambda r:'SO(%d)'%(2*r+1),'c':lambda r:'Sp(%d)'%r,'u':lambda r:'U(%d)'%r,'a':lambda r:'U(%d)+adj'%r}
SY={'-':' - ','=':' = ','>':' => ','<':' <= ','>>':' =3> ','<<':' <3= '}
def basis(sh):
    """generators of the group of copies with disjoint supports if possible"""
    H=[s for s in sh if any(s)]; H.sort(key=sum); g=[]; span={tuple([0]*len(sh[0]))}
    for x in H:
        if x not in span: g.append(x); span|={tuple((a+b)%2 for a,b in zip(x,y)) for y in span}
    return g
def text(N,E,sh,start=None):
    g=basis(sh); mk=[''.join('abcd'[k] for k,x in enumerate(g) if x[i]) for i in range(len(N))]; n=len(N); nb=nbrs(n,E)
    def nm(i): T,r,f=N[i]; return NM[T](r)+("'"+mk[i] if mk[i] else '')+('[%d]'%f if f else '')
    def path(i,p):                               # longest path from i
        b=[i]
        for s,j in nb[i]:
            if j!=p:
                q=[i]+path(j,i)
                if len(q)>len(b): b=q
        return b
    P=max((path(i,-1) for i in range(n)),key=lambda p:(len(p),))
    def leg(i,p):
        o=nm(i); K=[(s,j) for s,j in nb[i] if j!=p]
        if len(K)==1: return o+SY[K[0][0]]+leg(K[0][1],i)
        if K: o+=' {'+' , '.join((SY[s]+leg(j,i)).strip() for s,j in K)+'}'
        return o
    o=''
    for k,i in enumerate(P):
        o+=nm(i); br=[(s,j) for s,j in nb[i] if j not in P]
        if br: o+=' {'+' , '.join((SY[s]+leg(j,i)).strip() for s,j in br)+'}'
        if k+1<len(P): o+=SY[next(s for s,j in nb[i] if j==P[k+1])]
    return o
def load():
    """list of (target, nodes, edges, copies, box, number of allowed copies)"""
    return [(q['target'],nodes(q['nodes']),edges(q['edges']),copies(q['copies']),'box' if q['box'] else None,q['allowed']) for q in json.load(open(H+'/classes.json'))]
if __name__=='__main__':
    R=collect(H+'/search/matches.txt'); out=[]; f=open(H+'/classes.txt','w')
    for n in sorted(R,key=name_key):
        O=[]
        for L in R[n]:
            N,E,sh,box=best(L); O.append((N,E,sh,box,ncop(N,E,sh,box),len(L)))
        O.sort(key=lambda q:(rate(*q[:4]),text(*q[:3]))); print('%s: %d'%(n,len(O)),file=f)
        for N,E,sh,box,a,k in O:
            out.append(dict(target=n,nodes=snodes(N),edges=sedges(E),copies=scopies(sh),box=bool(box),allowed=a)); print('   %-104s %s of %s copies%s%s   (%d forms found)'%(text(N,E,sh),len(sh),a,', box' if box else '',', same-type edge' if same(N,E) else '',k),file=f)
    open(H+'/classes.json','w').write('[\n'+',\n'.join(map(json.dumps,out))+'\n]\n'); print(len(out),'classes')
