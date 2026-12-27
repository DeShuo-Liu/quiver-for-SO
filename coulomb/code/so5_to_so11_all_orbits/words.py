"""Rule for the long lists of (2^2,1^(N-4)) and (3,1^(N-3)): words made of runs S_b of Sp(1)[2] nodes (integer fluxes) and runs U_a of U(2) nodes (integer or half-odd
together), joined by double edges that point to the S runs.  One U(2) node of every U run is traceless, i.e. Sp(1); it must be the node next to an S run, to a x2 link
or to an SO(4) end.  words(n,defects) builds all of them; defects = 0 for the minimal orbit, 1 for the next one."""
import sys,itertools
import paths
class Q:
    def __init__(s): s.N=[];s.E=[];s.g=[]                                   # g: half-odd group of a node or None
    def add(s,x,g=None): s.N.append(x); s.g.append(g); return len(s.N)-1
    def edge(s,i,j,k='-'): s.E.append((i,j,k))
    def done(s):
        G=sorted({x for x in s.g if x is not None}); sh=[tuple(int(x is not None and dict(zip(G,v))[x]) for x in s.g) for v in itertools.product((0,1),repeat=len(G))]
        return s.N,s.E,sorted(sh)
RK={'F':2,'V':1,'A':0,'Q':1}; DEF={'F':0,'V':0,'A':1,'Q':1}
def urun(q,a,end,g,left=None):
    """U run of a nodes whose first node is linked (and traceless); end at the last node; returns the first node"""
    c0=None; prev=None
    for i in range(a):
        tr=i==0; last=i==a-1
        if tr: x=('c',1,4 if last and end=='A' else 0)
        else: x=('a' if last and end=='A' else 'u',2,0)
        k=q.add(x,g)
        if prev is not None: q.edge(prev,k)
        else: c0=k
        prev=k
    ab='d' if a==1 else 'u'
    if end=='F':
        for _ in (0,1): q.edge(prev,q.add((ab,1,0),g))
    if end=='V': q.edge(prev,q.add((ab,1,0)),'>')
    if end=='Q': q.edge(prev,q.add((ab,1,0),g),'=')
    if end=='E': k=q.add(('d',2,0),g); q.edge(prev,k); m=q.add(('c',1,0)); q.edge(k,m,'>'); q.edge(m,q.add(('d',1,0)))
    if end=='EE':
        k=q.add(('d',2,0),g); q.edge(prev,k)
        for _ in (0,1): m=q.add(('c',1,0),g); q.edge(k,m); q.edge(m,q.add(('d',1,0),g))
    return c0
def srun(q,b,end):
    """S run of b nodes; end 's' (SO(2)) or '*' (box 2 more) at the last node or None; returns first and last node"""
    ids=[]
    for i in range(b):
        k=q.add(('c',1,2+(2 if end=='*' and i==b-1 else 0)))
        if ids: q.edge(ids[-1],k)
        ids.append(k)
    if end=='s': q.edge(ids[-1],q.add(('d',1,0)))
    return ids[0],ids[-1]
def ends():
    """linked U runs of given rank (after removing the U(1)): (rank, number of defects, builder arguments)"""
    out=[]
    for a in range(1,12):
        for e in 'FVAQ':
            if a==1 and e=='A': continue                                      # only next to SO(4), see below
            out.append((2*a-1+RK[e],DEF[e],(a,e)))
    out.append((1+4,0,(1,'E'))); out.append((1+6,0,(1,'EE')))
    return out
def words(n,defects):
    D=n-3+defects; W=[]; EN=ends()
    def new(name,q): W.append((name,)+q.done())
    # one S run
    for l,r in (('s','s'),('s','*'),('*','*')):
        b=D-(l=='s')-(r=='s'); de=(l=='*')+(r=='*')
        if de==defects and b>=1:
            q=Q(); f,z=srun(q,b,r)
            if l=='s': q.edge(f,q.add(('d',1,0)))
            else: T,k,x=q.N[f]; q.N[f]=(T,k,x+2)
            new('S%d'%b,q)
    # one U run without a link: ends X, Y
    for a in range(1,12):
        for X,Y in itertools.combinations_with_replacement(('F','V','A','Q','E','EE'),2):
            rk=lambda e:{'E':4,'EE':6}.get(e) if e in ('E','EE') else RK[e]
            if 2*a-1+rk(X)+rk(Y)!=D or sum(DEF.get(e,0) for e in (X,Y))!=defects: continue
            if X in ('E','EE') and Y in ('E','EE') and a>1: continue           # both need the traceless node
            if X in 'FV' and Y in 'FV' and False: continue
            # the traceless node is next to E, otherwise the first one
            q=Q()
            if Y in ('E','EE'): X2,Y2=Y,X
            else: X2,Y2=X,Y
            if a==1 and 'A' in (X2,Y2) and not (X2 in ('E','EE')): 
                # U(2)+adjoint with a fork or a V: keep the U(1) removed at the U(1) node
                q=Q(); k=q.add(('a',2,0)); o=Y2 if X2=='A' else X2
                if o=='F': q.N[k]=('a',2,1); q.edge(k,q.add(('u',1,0))); new('%s-U1-%s'%(X,Y),q)
                continue
            c0=urun(q,a,Y2,0); 
            g=0; ab='d'
            if X2=='F':
                for _ in (0,1): q.edge(c0,q.add((ab,1,0),g))
            if X2=='V': q.edge(c0,q.add((ab,1,0)),'>')
            if X2=='Q': q.edge(c0,q.add((ab,1,0),g),'=')
            if X2=='A':
                # move the traceless node away from the adjoint node: build it from the other side
                q=Q(); c0=urun(q,a,'A',0)
                if Y2=='F':
                    for _ in (0,1): q.edge(c0,q.add((ab,1,0),g))
                if Y2=='V': q.edge(c0,q.add((ab,1,0)),'>')
                if Y2=='Q': q.edge(c0,q.add((ab,1,0),g),'=')
            if X2=='E': k=q.add(('d',2,0),g); q.edge(c0,k); m=q.add(('c',1,0)); q.edge(k,m,'>'); q.edge(m,q.add(('d',1,0)))
            if X2=='EE':
                k=q.add(('d',2,0),g); q.edge(c0,k)
                for _ in (0,1): m=q.add(('c',1,0),g); q.edge(k,m); q.edge(m,q.add(('d',1,0),g))
            new('%s-U%d-%s'%(X,a,Y),q)
    # links: x2 link between two linked runs
    if defects>=1:
        for (r1,d1,e1),(r2,d2,e2) in itertools.combinations_with_replacement(EN,2):
            if r1+r2==D and d1+d2+1==defects: q=Q(); i=urun(q,*e1,0); j=urun(q,*e2,0); q.edge(i,j,'='); new('U%d%s=U%d%s'%(e1+e2),q)
    # general words: S run with a left and a right end; ends of an S run: s, *, linked U run, or a U_1=U_c.. piece (Sp(1)' = linked run), or Sp(1)'=Sp(1)' => second S run,
    # whose outer end is s or a linked U run
    def send():
        o=[('s',1,0,None),('*',0,1,None)]
        for r,d,e in EN: o.append(('U',r,d,e))
        for r,d,e in EN: o.append(('U=U',1+r,d+1,e))
        for b in range(1,12):
            o.append(('U=US',2+b+1,1,(b,None)))
            for r,d,e in EN:
                if d==0 and e!=(1,'V'): o.append(('U=US',2+b+r,1,(b,e)))
        return o
    SE=send()
    def attach(q,node,s,g):
        k,r,d,e=s
        if k=='s': q.edge(node,q.add(('d',1,0)))
        if k=='*': T,x,f=q.N[node]; q.N[node]=(T,x,f+2)
        if k=='U': q.edge(urun(q,*e,g),node,'>')
        if k=='U=U': c=q.add(('c',1,0),g); q.edge(c,node,'>'); q.edge(c,urun(q,*e,g),'=')
        if k=='U=US':
            c=q.add(('c',1,0),g); q.edge(c,node,'>'); c2=q.add(('c',1,0),g); q.edge(c,c2,'='); f,z=srun(q,e[0],None if e[1] else 's'); q.edge(c2,f,'>')
            if e[1]: q.edge(urun(q,*e[1],g+2),z,'>')
    for i,l in enumerate(SE):
        for r in SE[i:]:
            if l[0] in 's*' and r[0] in 's*': continue
            b=D-l[1]-r[1]
            if b<1 or l[2]+r[2]!=defects: continue
            # a linked U run of one node with end V is the same as one more S node: leave it out;  X S_b <= U_1=U_1 => S_c Y is counted from one side only
            if any(x[0]=='U' and x[3]==(1,'V') for x in (l,r)): continue
            if r[0]=='U=US' and (l[3] or (),b)>(r[3][1] or (),r[3][0]): continue
            q=Q(); f,z=srun(q,b,None); attach(q,f,l,0); attach(q,z,r,1); new('%s%s S%d %s%s'%(l[0],l[3] or '',b,r[0],r[3] or ''),q)
    return W
ZW={'-':1,'=':2,'>':1,'<':2,'>>':1,'<<':3}      # zero weight of an SO(2r+1) node seen by the neighbour; the symbol is read from the SO(2r+1) node
RV={'-':'-','=':'=','>':'<','<':'>','>>':'<<','<<':'>>'}
def allsp(N,E):
    """write every SO(2r+1)[f] as Sp(r)[f+2] and give its neighbours the box of the zero weight"""
    f=[x[2] for x in N]
    for i,j,s in E:
        if N[i][0]=='b': f[j]+=ZW[s]
        if N[j][0]=='b': f[i]+=ZW[RV[s]]
    return [('c' if x[0]=='b' else x[0],x[1],g+(2 if x[0]=='b' else 0)) for x,g in zip(N,f)]
if __name__=='__main__':
    from testout import test
    from cls2 import Classes2
    from cls import normal,key
    from ao import run,orb,P
    from quivers import load
    from final import text
    R=load(); T={(r['n'],r['lam']):r for r in R}
    for de in (0,1):
        for n in range(6,(int(sys.argv[1]) if len(sys.argv)>1 else 12)+1):
            lam=((2,2)+(1,)*(n-4)) if de==0 else (3,)+(1,)*(n-3); W=words(n,de); t0='x'
            val=run([(N,E,sh,(0,)) for _,N,E,sh in W]); o=orb(lam); ok=[tuple(sum(x[0][i] for x in r)%P for i in (0,1))==tuple(o) for r in val]
            C=Classes2(); 
            for (nm,N,E,sh) in W: C.add(t0,N,E,sh,'box' if any(s[i] and N[i][2] for s in sh for i in range(len(N))) else None)
            f=lambda N,E,sh:C.find((t0,key(*normal(N,E,sh))))
            wk={}
            for (nm,N,E,sh),good in zip(W,ok): wk.setdefault(f(N,E,sh),[]).append((nm,good))
            line='so(%d) %-14s words %3d, different %3d, equal to the orbit %3d'%(n,lam[:3],len(W),len(wk),sum(all(g for _,g in v) for v in wk.values()))
            if (n,lam) in T:
                L=[q for q in T[n,lam]['quivers'] if q['kind']=='']
                for q in L: q['N']=allsp(q['N'],q['E']); C.add(t0,q['N'],q['E'],q['sh'],q['box'])
                lk={C.find((t0,key(*normal(q['N'],q['E'],q['sh'])))):q for q in L}; wk2={}
                for (nm,N,E,sh),good in zip(W,ok): wk2.setdefault(f(N,E,sh),[]).append((nm,good))
                line+=' | search %d, not a word: %s | words not found: %s'%(len(lk),[text(q['N'],q['E'],q['sh']) for k,q in lk.items() if k not in wk2],[v for k,v in wk2.items() if k not in lk])
            print(line,[nm for (nm,*_),g in zip(W,ok) if not g][:8],flush=True)
