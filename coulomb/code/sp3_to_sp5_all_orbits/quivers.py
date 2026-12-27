"""quivers.json: one record for every nilpotent orbit of sp(3), sp(4), sp(5) with the list of its quivers.  load() gives them as Python lists, text() writes one quiver as a line.
nodes   d r, b r, c r, u r = SO(2r), SO(2r+1), Sp(r), U(r);  e r = Sp(r) with a hypermultiplet in the second antisymmetric representation; [f] = box
edges   i-j ordinary, i=j ordinary counted twice, i>j and i<j double, iRj and iLj double and counted twice (R: i long, L: j long), i>>j and i<<j triple; open side at the long node
copies  the lattice copies that are summed: 1 = half-odd fluxes on this node; allowed = number of allowed copies
pos     positions of the nodes in the drawing (only where the automatic ones do not work)
kind    '' tree, 'loop' one closed loop, 'exchange' quiver divided by the exchange of its two equal paths (nodes 'paths')"""
import json,os,re
FILE=os.path.join(os.path.dirname(os.path.abspath(__file__)),'quivers.json')
def nodes(s): return [(m[1],int(m[2]),int(m[3] or 0)) for m in (re.match(r'([dbcue])(\d+)(?:\[(\d+)\])?$',w) for w in s.split())]
def edges(s): return [(int(m[1]),int(m[3]),m[2]) for m in (re.match(r'(\d+)(-|>>|<<|>|<|=|R|L)(\d+)$',w) for w in s.split())]
def copies(s): return [tuple(int(x) for x in w) for w in s.split()]
def load():
    out=[]
    for r in json.load(open(FILE)):
        Q=[dict(N=nodes(q['nodes']),E=edges(q['edges']),sh=copies(q['copies']),allowed=q['allowed'],lit=q.get('literature',''),kind=q.get('kind',''),pos=q.get('pos'),paths=q.get('paths')) for q in r['quivers']]
        out.append(dict(n=r['n'],lam=tuple(r['partition']),D=r['D'],special=r['special'],normal=r['normal'],target=r['target'],quivers=Q))
    return out
NM={'d':lambda r:'SO(%d)'%(2*r),'b':lambda r:'SO(%d)'%(2*r+1),'c':lambda r:'Sp(%d)'%r,'u':lambda r:'U(%d)'%r,'e':lambda r:'Sp(%d)+A2'%r}
SY={'-':' - ','=':' = ','>':' => ','<':' <= ','R':' =>(x2) ','L':' <=(x2) ','>>':' =3> ','<<':' <3= '}
FL={'-':'-','=':'=','>':'<','<':'>','R':'L','L':'R','>>':'<<','<<':'>>'}
def text(q):
    """one line; a prime marks the nodes that are half-odd together"""
    N,E,sh=q['N'],q['E'],q['sh']; n=len(N); nb=[[] for _ in N]; assert len(sh)<=2
    for i,j,s in E: nb[i].append((s,j)); nb[j].append((FL[s],i))
    def nm(i): T,r,f=N[i]; return NM[T](r)+("'" if len(sh)==2 and any(s[i] for s in sh) else '')+('[%d]'%f if f else '')
    if q['kind']=='loop': return None
    def path(i,p):
        b=[i]
        for s,j in nb[i]:
            if j!=p:
                c=[i]+path(j,i)
                if len(c)>len(b): b=c
        return b
    P=max((path(i,-1) for i in range(n)),key=len)
    def leg(i,p): return nm(i)+''.join(SY[s]+leg(j,i) for s,j in nb[i] if j!=p)
    o=''
    for k,i in enumerate(P):
        o+=nm(i); br=[(s,j) for s,j in nb[i] if j not in P]
        if br: o+=' {'+' , '.join((SY[s]+leg(j,i)).strip() for s,j in br)+'}'
        if k+1<len(P): o+=SY[next(s for s,j in nb[i] if j==P[k+1])]
    return o
