"""sp(n): the chains of rule 1 written with ordinary nodes, compared with the quivers of the lists.        python3 sp_chains.py [n ...]
Rule 1 (note of 31 December) has nodes Sp(k) at a singular point.  They contribute T_k(s), s = the fluxes of the neighbours, filled up with zeros:
  T_1(s1,s2)  = U(1)_f with |f +- (s1-s2)/2|                                                             (T[SU(2)])
  T_2(s1..s4) = SO(2)_w - Sp(1)_M with |M +- n_i|,  n = (s1+s2+s3+s4)/2, (s1+s2-s3-s4)/2, (s1-s2+s3-s4)/2, (s1-s2-s3+s4)/2        (triality of so(8))
Other nodes:  SO(4) has the fluxes (a+b,a-b).  SO(4)^- : flux c of Sp(1), and the sum over epsilon makes the fluxes M of its neighbours free in Z/2.  A single O(4) is Sp(2) with a loop, a single O(2) is Sp(1) with a loop.
If several O nodes have one common reflection, the program uses the double cover (SO nodes, no reflection).
For every orbit with nodes Sp(1), Sp(2) only, it looks for basic moves (moves.py) that lead from the chain to the quivers of the lists, and to the quiver of rule 2."""
import sys,time
from multiprocessing import Pool
from pieces import F,add,sc,H,Fr; from normal_form import form,key; from load import load,theory; from joined import joined
def partitions(n,mx):
    if n==0: yield (); return
    for a in range(min(n,mx),0,-1):
        for p in partitions(n-a,a): yield (a,)+p
def orbits(n): return [p for p in partitions(2*n,2*n) if p[0]>1 and all(a%2==0 or p.count(a)%2==0 for a in p)]
def chain(l):
    """rule 1: {gap: (type, size, box)} and the groups of nodes with one common reflection"""
    N=sum(l); L=list(l)+[0]*(N-len(l)); s=[0]
    for x in L: s.append(s[-1]+x-1)
    size=[0]+[2*((s[i]+1)//2) if i%2 else s[i]+(s[i]%2 or (L[i-1]==L[i] and L[i]%2==0)) for i in range(1,N)]+[0]
    node={i:('Sp' if i%2 else 'SO-' if s[i]%2 else 'SO',size[i]//2 if i%2 else size[i],2*size[i]-size[i-1]-size[i+1]) for i in range(1,N)}
    e=[i+1 for i,x in enumerate(L) if x%2==0]; G=[[i for i in range(a,b) if i%2==0] for a,b in zip(e,e[1:]) if L[a-1]>L[b-1] and a%2==0]
    return node,[g for g in G if g]
def text(l):
    node,G=chain(l); o={i for g in G for i in g}
    return ' - '.join('%s(%d)%s%s'%('Sp' if t=='Sp' else 'O' if i in o else 'SO',r,'^-' if t=='SO-' else '','[%d]'%f if f else '') for i,(t,r,f) in sorted(node.items(),reverse=True))
def spin8(s):
    out=[]
    for e in ((1,1,1,1),(1,1,-1,-1),(1,-1,1,-1),(1,-1,-1,1)):
        f={}
        for x,c in zip(s,e): f=add(f,sc(x,Fr(c,2)))
        out.append(f)
    return out
def formula(l,cover=False):
    """the chain as a formula with named fluxes (flevel.F); cover: without the reflections"""
    node,G=chain(l); G=[] if cover else G; V=[];T=[];Gn=[];fl={};eps=[]; pm=lambda x,y:[add(x,y),add(x,y,-1)]
    for i,(t,r,f) in node.items():
        if i%2: continue
        g=[h for h in G if i in h]; assert not g or len(g[0])==1,'common reflection'
        if t=='SO-': x=['c%d_%d'%(i,a) for a in range(r//2-1)]; eps.append(i); assert not f; T+=[({v:2},-2,1) for v in x]
        elif r==4: x=['a%d'%i,'b%d'%i]; T+=[({v:2},-2,1) for v in x]
        else: x=['m%d_%d'%(i,a) for a in range(r//2)]; T+=[({v:1},-2,1) for v in x if r%2]
        z=[{v:1} for v in x]; V+=x; Gn+=[{v:1} for v in x]
        if t=='SO' and r==4:
            if g: T+=[(y,0,1) for y in pm(*z)]
            z=pm(*z); Gn.append({v:H for v in x})
        else:
            T+=[(y,-2,1) for a in range(len(z)) for b in range(a) for y in pm(z[a],z[b])]
            if g: assert r==2; T.append((z[0],0,1))
        T+=[(y,f,0) for y in z if f]; fl[i]=z
    L=[]
    for i,(t,k,f) in node.items():
        if i%2==0: continue
        s=fl.get(i-1,[])+fl.get(i+1,[]); s+=[{}]*(2*k-len(s))
        if k==1: x=['f%d'%i]; n=[sc(add(s[0],s[1],-1),H)]; c=x[0]
        elif k==2: x=['M%d'%i,'w%d'%i]; n=spin8(s); c=x[0]; T+=[({c:2},-2,1)]+[(y,1,0) for y in pm({c:1},{x[1]:1})]
        else: raise ValueError('Sp(%d)'%k)
        V+=x; T+=[(y,1,0) for m in n for y in pm({c:1},m)]; L.append((i,x,n[0]))
    out=[]
    for g in Gn:
        h=dict(g)
        for i,x,n in L: h.update({u:sum(Fr(c)*Fr(g.get(v,0)) for v,c in n.items()) for u in x})
        out.append(h)
    return F(V,T,out+[{u:1} for i,x,n in L for u in x]+[{u:H for i,x,n in L if abs(i-j)==1 for u in x} for j in eps])
def rule2(l,half):
    """(2^k,1^(2n-2k)): U(s_1)-...-U(s_(n-1)) <= U(s_n);  half: also half-odd fluxes on the last node (double cover for even k)"""
    n=sum(l)//2; k=l.count(2); N=[('u',min(i,k),(2 if k==n else 1) if i==k else 0) for i in range(1,n+1)]
    return form(N,[(i,i+1,'-') for i in range(n-2)]+[(n-1,n-2,'>')],[(0,)*(n-1)+(1,)] if half else None)
def job(l):
    n=sum(l)//2; Q=[r['quivers'] for r in load() if r['alg']=='sp' and r['n']==n and tuple(r['partition'])==l]; Q=Q[0] if Q else []; cov=False; o=[]
    try: f=formula(l).theory()
    except AssertionError: cov=True
    except ValueError: return None
    if cov:
        try: f=formula(l,True).theory()
        except ValueError: return None
    show=lambda m: 'same formula' if m==[] else 'no path found' if m is None else 'moves '+','.join(x.replace('-','').replace('b',"'").replace('c',"''") for x in m)
    ex=[i for i,q in enumerate(Q) if q.get('kind')=='exchange']
    for i,q in enumerate(Q):
        if cov and i not in ex: continue
        o.append('no. %d%s: %s'%(i+1,' (double cover)' if cov else '',show(joined(f,theory(q),12))))
    if l[0]==2: o.append('rule 2%s: %s'%(' (double cover)' if cov else '',show(joined(f,rule2(l,cov),60 if l.count(2)==2 else 12,10**6))))
    return l,cov,f[0],o
if __name__=='__main__':
    ns=[int(x) for x in sys.argv[1:]] or [3,4]
    with Pool() as p:
        for n in ns:
            for r in p.imap(job,orbits(n)):
                if r: l,cov,D,o=r; print('sp(%d) %-26s %s   rank %d\n     %s'%(n,str(list(l)).replace(' ',''),text(l),D,'\n     '.join(o) or 'no quiver in the lists'),flush=True)
