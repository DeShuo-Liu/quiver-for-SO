"""Groups the quivers of forms.txt that equal an orbit.  Two quivers are in one class if their monopole formulas agree term by term after rescaling the flux of
rank-one nodes all of whose edges are long (canon.py), or if they are one quiver of U nodes and its Sp(1) = SU(2) form with an overall U(1) removed at another node.
usage: classes.py hits.txt forms.txt"""
import sys,os; H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H,os.path.join(H,'..')]
from canon import parse,canon
from forms import comps
from so8_all import show
from collections import defaultdict
EQ=set()
for l in open(sys.argv[2]):
    if 'EQUAL' in l: EQ.add((l.split()[1],l[18:].split('  ')[0].strip()))
def framings(N,E):
    """the quiver of U nodes behind a quiver with an overall U(1) removed: canonical strings of all places where the U(1) can be removed, or None"""
    ed=[(i,s,j) for i,s,j in E]; N=list(N)
    sp=[i for i,n in enumerate(N) if n[0]=='c' and n[1]==1 and n[2]==0]; ty=[n[0] for n in N]
    if any(t not in 'ua' and i not in sp for i,t in enumerate(ty)) or len(sp)>1: return None
    if len(sp)==1 and all(n[2]==0 for n in N): return N[:sp[0]]+[('u',2,0)]+N[sp[0]+1:],ed       # U(1) removed at a U(2) node
    if not sp and sum(n[2]>0 for n in N)==1: return N,ed                                            # removed at a U(1) node, which became the box
    return None
def unframed(N,E):
    q=framings(N,E)
    if q is None: return None
    N,ed=q; out=[]
    for i,(T,r,f) in enumerate(N):
        if f: out.append((i,f))
    base=N[:]; cands=[]
    if out:
        i,f=out[0]; T,r,_=N[i]
        for k,mult in ((s,m) for s,m in (('-',1),('=',2),('>',2))):                                 # box f = one U(1): f flavours = edge '-' (f=1), '=' (f=2) or a double edge '>' (f=2)
            if mult==f: cands.append((base[:i]+[(T,r,0)]+base[i+1:]+[('u',1,0)],ed+[(i,k,len(base))]))
    else: cands.append((base,ed))
    return cands
if __name__=='__main__':
    G=defaultdict(list); par={}
    def find(x):
        par.setdefault(x,x)
        while par[x]!=x: x=par[x]
        return x
    for l in open(sys.argv[1]):
        if not l.startswith('HIT'): continue
        o,name,N,E,lat=parse(l); s=show(N,[(i,j,k) for i,k,j in E])
        if (name,s) not in EQ: continue
        key,_=canon(N,E,''); k=(name,'F',key); G[find(k)]; par.setdefault(k,k); w=(name,show(N,[(i,j,x) for i,x,j in E]))
        G[k].append(w)
        U=unframed(N,E)
        for q in U or []:
            uk=(name,'U',canon(q[0],q[1],'')[0]); G.setdefault(uk,[]); a,b=find(k),find(uk); par[a]=b
    C=defaultdict(set)
    for k,L in G.items():
        for w in L: C[find(k)].add(w[1])
    byorb=defaultdict(list)
    for k,L in C.items(): byorb[k[0]].append(sorted(L,key=lambda s:(len(s),s)))
    for name in sorted(byorb):
        print('%s: %d classes'%(name,len(byorb[name])))
        for L in sorted(byorb[name],key=lambda L:len(L[0])): print(('    %-78s %s'%(L[0],'also '+' ; '.join(L[1:]) if L[1:] else '')).rstrip())
