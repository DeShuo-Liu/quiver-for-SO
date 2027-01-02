"""Connects all quivers of every orbit closure of the lists that has more than one.      python3 connect.py [lowest n] [highest n] [seconds for the basic moves]
Each quiver is turned into its monopole formula (lattice, 2 Delta, reflections).  Steps: the basic moves (moves.py), move A1 on every tail T[SO(6)], and the links of chains.py.
Two formulas are the same when they agree up to a linear change of the fluxes (normal_form.key).  Prints for every closure the parts that the basic moves alone connect, and the parts with all moves."""
import sys,time
from multiprocessing import Pool
from moves import moves; from normal_form import key; from flevel import tails6,tailA; from chains import *
def images(q):
    """formulas reached by replacing T[SO(6)] tails of a quiver by T[SU(4)] (move A1)"""
    try: f=quiver(q)
    except ValueError: return []
    out=[];st=[(f,0)]
    while st:
        g,d=st.pop()
        for t in tails6(g):
            for ch in (1,-1):
                h=tailA(g,*t,tag='t%d%s'%(d,t[0]),chir=ch)
                if h is not None: out.append(h); st.append((h,d+1))
    return out
def job(a):
    k,tl=a; t0=time.time(); Qs=R[k]; n=len(Qs); par={}; th={}; fr=[]
    def find(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    def put(t):
        c=key(t)
        if c not in par: par[c]=c; th[c]=t; fr.append(c)
        return c
    def union(a,b):
        a,b=find(a),find(b)
        if a!=b: par[a]=b
    K=[]
    for i,q in enumerate(Qs):
        if q.get('reflection'): par['q%d'%i]='q%d'%i; K.append('q%d'%i)                             # O nodes: only reached through chains.py
        else: K.append(put(theory(q)))
    def grow(tl):
        """basic moves, breadth first, until everything is connected or nothing new comes"""
        t1=time.time(); 
        while fr and len({find(x) for x in K})>1 and time.time()-t1<tl:
            x=fr.pop(0)
            for nm,t in moves(*th[x]):
                c=key(t)
                if c[0]=='degenerate': continue
                if c not in par: par[c]=c; th[c]=t; fr.append(c)
                union(x,c)
    def parts():
        d={}
        for i,x in enumerate(K): d.setdefault(find(x),[]).append(i+1)
        return sorted(d.values())
    grow(tl); basic=parts(); used=[]
    if len(basic)>1:
        for i,q in enumerate(Qs):
            for f in images(q): union(K[i],put(f.theory())); used.append('A1 at no. %d'%(i+1))
        for i,j,name,f in CHAINS.get(k,[]): union(K[i-1],put(f().theory())); used.append('%s from no. %d'%(name,i))
        if k==('so',10,(3,3,2,2)):
            s,z=reflected(); a,b=put(t3322().theory()),put(s.theory()); union(K[0],a); union(b,put(z.theory())); used.append('T2,1,E1,A1 from no. 1, W at four nodes')
        for x in list(th):
            if x not in fr: fr.append(x)
        fr.sort(key=lambda x: 0 if x in K else -1); grow(40)
    return k,n,basic,parts(),sorted(set(used)),round(time.time()-t0,1)
def short(p):
    def run(L):
        out=[];i=0
        while i<len(L):
            j=i
            while j+1<len(L) and L[j+1]==L[j]+1: j+=1
            out.append(str(L[i]) if i==j else '%d-%d'%(L[i],L[j])); i=j+1
        return ','.join(out)
    return ' | '.join(run(x) for x in p)
if __name__=='__main__':
    a=[int(x) for x in sys.argv[1:]]+[0,99,20][len(sys.argv)-1:]; lo,hi,tl=a
    W=[k for k in R if len(R[k])>1 and lo<=k[1]<=hi]; res={}
    with Pool() as p:
        for x in p.imap_unordered(job,[(k,tl) for k in sorted(W,key=lambda k:-len(R[k])*k[1]**2)]): res[x[0]]=x
    for k in W: _,n,b,a,u,s=res[k]; print('%s(%d) %-28s %3d quivers   basic moves: %-34s %s   %.1f s'%(k[0],k[1],str(list(k[2])).replace(' ',''),n,'all connected' if len(b)==1 else short(b),'' if len(b)==1 else 'with '+('; '.join(u) or '-')+': '+('ALL CONNECTED' if len(a)==1 else short(a)),s))
    print(len(W),'closures,',sum(len(R[k]) for k in W),'quivers;',sum(len(res[k][2])==1 for k in W),'connected by the basic moves alone;',sum(len(res[k][3])==1 for k in W),'connected with all moves')
