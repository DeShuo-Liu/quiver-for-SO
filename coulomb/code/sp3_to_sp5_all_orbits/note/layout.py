"""Positions of the nodes of a tree quiver on the page."""
FLIP={'-':'-','=':'=','>':'<','<':'>','R':'L','L':'R','>>':'<<','<<':'>>'}
def nbrs(n,E):
    """neighbours of every node, with the edge symbol read from the node"""
    nb=[[] for _ in range(n)]
    for i,j,s in E: nb[i].append((s,j)); nb[j].append((FLIP[s],i))
    return nb
def place(N,E):
    """coordinates of the nodes: main line at y=0, two legs at a branching end at y=+-1, further legs vertical"""
    n=len(N); nb=nbrs(n,E); deg=[len(x) for x in nb]
    def leg(i,p):
        o=[i]
        while True:
            K=[j for s,j in nb[o[-1]] if j!=p]
            if len(K)!=1: return o,K
            p=o[-1]; o.append(K[0])
    def depth(i,p): return 1+max([depth(j,i) for s,j in nb[i] if j!=p],default=0)
    B=[i for i in range(n) if deg[i]>=3]; pos={}
    def legs_out(i,used,side):
        """put the remaining simple legs of the branching node i on the given side (-1 left, +1 right)"""
        L=[leg(j,i)[0] for s,j in nb[i] if j not in used]
        return sorted(L,key=len)
    if not B:
        ends=[i for i in range(n) if deg[i]<=1]; p=leg(ends[0],-1)[0]
        return {i:(k,0) for k,i in enumerate(p)}
    if len(B)==1:
        b=B[0]; L=sorted((leg(j,b)[0] for s,j in nb[b]),key=lambda l:(len(l),max(N[i][1] for i in l))); pos[b]=(0,0)
        if len(L)==3: left,right=L[:2],L[2:]
        elif len(L)==4: left,right=L[:2],L[2:]
        else: raise ValueError('degree')
        for side,X in ((-1,left),(1,right)):
            if len(X)==1:
                for k,i in enumerate(X[0]): pos[i]=(side*(k+1),0)
            else:
                for y,l in zip((1,-1),X):
                    for k,i in enumerate(l): pos[i]=(side*(k+0.78),y)
        return pos
    # path between the two outermost branching nodes
    def path(a,b,p=-1):
        if a==b: return [a]
        for s,j in nb[a]:
            if j!=p:
                q=path(j,b,a)
                if q: return [a]+q
        return None
    P=max((path(a,b) for a in B for b in B if a<b),key=len)
    for k,i in enumerate(P): pos[i]=(k,0)
    for side,e in ((-1,P[0]),(1,P[-1])):
        X=[leg(j,e)[0] for s,j in nb[e] if j not in P]; X.sort(key=len)
        if len(X)==1: X=[X[0]]
        if len(X)>2: raise ValueError('degree')
        for y,l in zip((1,-1) if len(X)==2 else (0,),X):
            for k,i in enumerate(l): pos[i]=(pos[e][0]+side*(k+(0.78 if y else 1)),y)
    for i in P[1:-1]:
        X=[leg(j,i)[0] for s,j in nb[i] if j not in P]
        if len(X)>1 or any(len(l)>1 for l in X): raise ValueError('inner leg')
        for l in X: pos[l[0]]=(pos[i][0],1.45)
    assert len(pos)==n; return pos
def flip(N,E,pos):
    """start with the end that the notes use: SO(2) first for chains of SO and Sp nodes, U(1) first for unitary ones, otherwise the branching end first"""
    xs=[p[0] for p in pos.values()]; m=max(xs)+min(xs); y0=[i for i in pos if pos[i][1]==0 or True]
    L=[i for i in pos if pos[i][0]==min(xs)]; R=[i for i in pos if pos[i][0]==max(xs)]
    w=lambda S:(len(S)<2,-0.0+sum(N[i][2] for i in S),sum(N[i][1] for i in S)); 
    return {i:(m-p[0],p[1]) for i,p in pos.items()} if w(R)<w(L) else pos
