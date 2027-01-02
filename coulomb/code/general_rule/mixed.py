"""Quivers that mix the two rules, for the orbits whose matrices have only one pair of eigenvalues +c,-c in every block:
(2^2,1^(N-4)) and (3,1^(N-3)) of so(N), N > 5, and (2,1^(2n-2)) of sp(n).

A row of nodes.  Every node has a label p, the size of the block so(p) of the matrix it belongs to.
  S node   Sp(1)[2] with integer flux c                       (rule 1, the node between equal odd entries)
  U node   U(2); in every run of U nodes one is Sp(1), because one U(1) decouples        (rule 2)
Left ends of the row (the label of the first node):
  SO(2)-S 3 ,  U(1)<=U 3 ,  two U(1)-U 4 ,  and at the Sp(1) node of a run:  SO(2)-Sp(1)<=SO(4)-U 6 ,  two legs SO(2)-Sp(1)-SO(4)-U 8
Steps:  S-S and U=>S, S<=U: p grows by 1;  U-U: p grows by 2.
Right ends:  the same with N-p instead of p                                   gives (2^2,1^(N-4)) of so(N)
             p = N-1: S node with box 4 instead of 2, or U node with a loop;  p = N-2: U node with an edge x2 to U(1);  two U nodes with labels p, N-p joined by a x2 edge
                                                                              gives (3,1^(N-3)) of so(N)
             p = n: Sp(1) node of a U run joined to one SO(2), integer fluxes;  or p < n-1 and  Sp(1)-U(1)=>U(1)-...-U(1)<=U(1) with n-p short and long U(1) nodes on the right
                                                                              gives (2,1^(2n-2)) of sp(n)
Edges between a U run and the rest end at its Sp(1) node.  All nodes of one U run are half-odd together, with everything that is joined to it by ordinary or x2 edges."""
import itertools
START={'F':4,'V':3,'E':6,'EE':8,'Q':2,'A':1}
class Q:
    def __init__(s): s.N=[];s.E=[];s.g=[]
    def add(s,T,r,f=0,g=None): s.N.append((T,r,f)); s.g.append(g); return len(s.N)-1
    def edge(s,i,j,k='-'): s.E.append((i,j,k))
    def box(s,i,f): T,r,x=s.N[i]; s.N[i]=(T,r,x+f)
    def out(s,integer=False):
        G=sorted({x for x in s.g if x is not None}); sh=[tuple(int(x is not None and v[G.index(x)]) for x in s.g) for v in itertools.product((0,1),repeat=len(G))]
        return s.N,s.E,[(0,)*len(s.N)] if integer else sorted(sh)
def so4(q,e,g):
    """the ends with an SO(4) node; returns this node"""
    k=q.add('d',2,0,g)
    if e=='E': m=q.add('c',1); q.edge(k,m,'>'); q.edge(m,q.add('d',1))
    else:
        for _ in (0,1): m=q.add('c',1,0,g); q.edge(k,m); q.edge(m,q.add('d',1,0,g))
    return k
def end(q,i,e,g):
    """puts the end e on the U node i"""
    ab='d' if q.N[i][0]=='c' else 'u'
    if e=='F': [q.edge(i,q.add(ab,1,0,g)) for _ in (0,1)]
    if e=='V': q.edge(i,q.add(ab,1),'>')
    if e=='Q': q.edge(i,q.add(ab,1,0,g),'=')
    if e=='A': T,r,f=q.N[i]; q.N[i]=('c',1,f+4) if T=='c' else ('a',2,f)
    if e in ('E','EE'): q.edge(i,so4(q,e,g))
def urun(q,a,e,g):
    """a U nodes, the first one is Sp(1), the end e at the last one; returns the first"""
    first=i=q.add('c',1,0,g)
    for _ in range(a-1): j=q.add('u',2,0,g); q.edge(i,j); i=j
    end(q,i,e,g); return first
def tails(limit,ends='FVE'):
    """('s',2) and all U runs that can be joined at the Sp(1) node: (kind, label)"""
    T=[(('s',),2)]
    for e in ('F','V','E','EE'):
        for a in range(1,limit):
            if e in ('E','EE') and a>1: break
            if START[e]+2*(a-1)<=limit: T.append(((a,e),START[e]+2*(a-1)))
    return T
def attach(q,i,t,g):
    """joins the S node i to a tail"""
    if t==('s',): q.edge(i,q.add('d',1))
    else: q.edge(urun(q,t[0],t[1],g),i,'>')
def srun(q,b):
    I=[q.add('c',1,2) for _ in range(b)]
    for i,j in zip(I,I[1:]): q.edge(i,j)
    return I
def unode(q,t,g,h=11):
    """a U node that can be joined on its right: t = (a,e), or (tail,b): tail, b S nodes, then one U node"""
    if isinstance(t[0],int): return urun(q,t[0],t[1],g)
    I=srun(q,t[1]); attach(q,I[0],t[0],h); u=q.add('c',1,0,g); q.edge(u,I[-1],'>'); return u
def unodes(limit):
    T=tails(limit); return [x for x in T if x[0]!=('s',)]+[((t,b),p+b+1) for t,p in T for b in range(1,limit) if p+b+1<=limit]
def minimal_so(N):
    T=tails(N); W=[]
    for x,(l,p) in enumerate(T):
        for r,k in T[x:]:
            b=N-1-p-k
            if b>=1: q=Q(); I=srun(q,b); attach(q,I[0],l,1); attach(q,I[-1],r,2); W.append(q.out())
    for e,f in itertools.combinations_with_replacement(('F','V','E','EE'),2):
        a2=N-START[e]-START[f]+2
        if a2<2 or a2%2: continue
        a=a2//2
        if a>1 and e in ('E','EE') and f in ('E','EE'): continue
        if f in ('E','EE'): e,f=f,e
        q=Q(); i=urun(q,a,f,1); end(q,i,e,1); W.append(q.out())
    for e in ('E','EE'):                                                      # the SO(4) node without the U node: joined to SO(2) if N-p = 2, box 2 if N-p = 1
        if N-START[e]==2: q=Q(); q.edge(so4(q,e,1),q.add('d',1,0,1)); W.append(q.out())
        if N-START[e]==1: q=Q(); q.box(so4(q,e,1),2); W.append(q.out())
    return W
def next_so(N):
    T=tails(N); W=[]
    for l,p in T:
        b=N-1-p
        if b>=1: q=Q(); I=srun(q,b); q.box(I[-1],2); attach(q,I[0],l,1); W.append(q.out())
        for e in 'AQ':
            for a in range(1,N):
                b=N-1-p-START[e]-2*(a-1)
                if b>=1: q=Q(); I=srun(q,b); attach(q,I[0],l,1); attach(q,I[-1],(a,e),2); W.append(q.out())
    for e in ('F','V','E','EE'):
        for f in 'AQ':
            a2=N-START[e]-START[f]+2
            if a2<2 or a2%2: continue
            q=Q(); i=urun(q,a2//2,f,1); end(q,i,e,1); W.append(q.out())
        if N==START[e] and e in ('E','EE'): q=Q(); q.box(so4(q,e,1),2); W.append(q.out(True))
    U=unodes(N)
    for x,(l,p) in enumerate(U):
        for r,k in U[x:]:
            if p+k==N: q=Q(); i=unode(q,l,1,2); j=unode(q,r,1,3); q.edge(i,j,'='); W.append(q.out())
    return W
def minimal_sp(n):
    W=[]
    for t,p in unodes(n):
        if p==n: q=Q(); i=unode(q,t,1); q.edge(i,q.add('d',1,0,1)); N,E,sh=q.out(); keep=[s for s in sh if not s[i]]; W.append((N,E,keep))
        if p<=n-2:
            q=Q(); i=unode(q,t,1); u=q.add('u',1,0,1); q.edge(i,u); I=[q.add('u',1) for _ in range(n-p)]; q.edge(u,I[0],'>')
            for x,y in zip(I,I[1:-1]): q.edge(x,y)
            q.edge(I[-2],I[-1],'<'); W.append(q.out())
    return W
TYPE={'c':'Sp','d':'SO','u':'U','a':'U'}
def text(q):
    """a quiver as a line of text, along its longest path; further legs in { }.  Nodes with one ' can have half-odd fluxes, all together, those with two or three ' likewise."""
    nd,ed,sh=q; g=[s for s in sh if any(s)]; g=[s for s in g if not any(t!=s and all(a>=b for a,b in zip(s,t)) for t in g)]; adj={i:[] for i in range(len(nd))}
    for i,j,k in ed: adj[i].append((j,k)); adj[j].append((i,{'>':'<','<':'>'}.get(k,k)))
    arrow={'-':'-','=':'=','>':'=>','<':'<='}
    def name(i): T,r,f=nd[i]; return '%s(%d)%s%s%s'%(TYPE[T],2*r if T=='d' else r,''.join("'"*(1+a) for a,s in enumerate(g) if s[i]),'[%d]'%f if f else '','+adj' if T=='a' else '')
    def far(i,p=None): return [i]+max([far(j,i) for j,_ in adj[i] if j!=p],key=len,default=[])
    def leg(j,p,k): return arrow[k]+' '+name(j)+''.join((' {%s}' if len(adj[j])>2 else ' %s')%leg(x,j,e) for x,e in adj[j] if x!=p)
    P=far(far(0)[-1]); out=name(P[0])
    for a,b in zip(P,P[1:]): out+=' '+arrow[dict(adj[a])[b]]+' '+name(b)+''.join(' {%s}'%leg(j,b,k) for j,k in adj[b] if j not in P)
    return out
def quivers(alg,l):
    """the mixed quivers of the orbit l, each only once, without the chain and without the quiver of rule 2"""
    from normal_form import form,key
    from quiver import folded,so_chain
    l=tuple(l); N=sum(l); n=N//2; ones=l[1:]==(1,)*(N-l[0]); q=folded(alg,l); seen={key(form(q[0],q[1]))} if q else set()
    if alg=='so' and N>5 and (l==(2,2)+(1,)*(N-4) or l[0]==3 and ones):
        W=minimal_so(N) if l[0]==2 else next_so(N); c,_=so_chain(l); g=sorted(c)
        seen.add(key(form([('c',c[i][1],c[i][2]) if c[i][0]=='Sp' else ('d',c[i][1]//2,c[i][2]) for i in g],[(a,a+1,'-') for a in range(len(g)-1)])))
    elif alg=='sp' and n>2 and l[0]==2 and ones: W=minimal_sp(n)
    else: return []
    out=[]
    for w in W:
        k=key(form(*w))
        if k not in seen: seen.add(k); out.append(w)
    return out
