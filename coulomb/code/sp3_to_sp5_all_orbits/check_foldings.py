"""The quivers of the list with double edges as foldings: the larger quiver (long part once, short part twice), its rank, h and flavour algebra (gauge_rules.py), and the case of search/gauge/parents.py that
covers it.  Section 5 of the note: all of them are covered, except for some of the minimal orbits (2,1^(2n-2))"""
import os,sys; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(1,os.path.join(HERE,'search','gauge'))
import quivers,parents
from gauge_rules import rules
def larger(N,E):
    """nodes and edges of the larger quiver, rank of the long part, number of copies of the short part"""
    c=list(range(len(N))); col={}
    def f(x):
        while c[x]!=x: x=c[x]
        return x
    for i,j,s in E:
        if s in '-=': c[f(i)]=f(j)
    for i,j,s in E:
        if s not in '-=': l,k=(i,j) if s in ('>','R','>>') else (j,i); assert col.setdefault(f(l),1)==1 and col.setdefault(f(k),0)==0      # only two lengths
    cp=3 if any(len(s)==2 for _,_,s in E) else 2; M=[]; ix={}; F=[]
    for i,x in enumerate(N):
        for k in range(1 if col[f(i)] else cp): ix[i,k]=len(M); M.append(x)
    for i,j,s in E:
        if s in '-=': F+=[(ix[i,k],ix[j,k],s) for k in range(1 if col[f(i)] else cp)]
        else: l,k=(i,j) if s in ('>','R','>>') else (j,i); F+=[(ix[l,0],ix[k,z],'=' if s in 'RL' else '-') for z in range(cp)]
    return M,F,sum(x[1] for i,x in enumerate(N) if col[f(i)]),cp
code=lambda b:100+int(b[2:]) if isinstance(b,str) else b
def covered():
    """[(orbit, number of the quiver, copies of the short part, D, h, flavour, names of the cases)]"""
    C={}; o=[]
    for k,v in parents.cases(parents.ALL).items():
        for l in {a for a,b in v}: C.setdefault((l,)+k[2:6]+(tuple(sorted(x for x in k[6:8] if x)),),[]).append(k[0])
    for r in quivers.load():
        for n,q in enumerate(r['quivers']):
            if all(s in '-=' for _,_,s in q['E']): continue
            M,F,DL,cp=larger(q['N'],q['E']); h,(t,a,big)=rules(M,F); D=sum(x[1] for x in M)
            o.append((r['lam'],n+1,cp,D,h,(t,a,big),C.get((r['lam'],D,h,t,a,tuple(sorted(map(code,big)))),[]) if cp==2 else []))
    return o
def exceptional():
    """f4 for n=3 and e6 for n=4: rank D of the orbit that lambda generates there, from the Jordan blocks of the adjoint representation 52 = (21,1)+(1,3)+(14',2) or 78 = 36 + 42, and 2 D(lambda) - D, the rank of the long part"""
    from collections import Counter
    from itertools import combinations
    from dual_partitions import parts,isC,dimC
    ext=lambda w,k: Counter(sum(c) for c in combinations(w,k)); o=[]
    for n,dim in ((3,52),(4,78)):
        for l in parts(2*n):
            if not isC(l) or l[0]==1: continue
            w=[x for p in l for x in range(1-p,p,2)]; c=ext(w,2); c.update(2*x for x in w)
            if n==3: e=ext(w,3); e.subtract(Counter(w)); c[0]+=3; c.update({k:2*v for k,v in e.items()})
            else: e=ext(w,4); e.subtract(ext(w,2)); c.update(e)
            assert sum(c.values())==dim; D=(dim-c[0]-c[1])//2; o.append((n,l,D,dimC(l)-D))
    return o
if __name__=='__main__':
    X=exceptional(); print('f4 and e6: the long part would have rank',{'sp(%d)'%n:sorted({x[3] for x in X if x[0]==n}) for n in (3,4)}); assert all(x[3]<0 for x in X)
    W=covered(); minimal=lambda l:l[:2]==(2,1)
    for l,n,cp,D,h,f,c in W: print(','.join(map(str,l)),'no.%d'%n,'larger quiver: short part x%d, D=%d h=%g u1^%d su2^%d %s'%(cp,D,h,f[0],f[1],f[2] or ''),'|',' '.join(c) or 'not covered')
    A=[x for x in W if not minimal(x[0])]; print('covered: %d of the %d quivers with double edges of orbits that are not minimal, %d of %d of the minimal orbits'%(sum(bool(x[6]) for x in A),len(A),sum(bool(x[6]) for x in W)-sum(bool(x[6]) for x in A),len(W)-len(A)))
