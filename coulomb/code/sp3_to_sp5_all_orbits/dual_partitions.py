"""T_rho[SO(2n+1)]: for every partition rho of so(2n+1), special or not, the dual orbit lambda of sp(n) that its Coulomb branch covers, the dimension h of the Higgs branch and the flavour algebra"""
from collections import Counter
def parts(n,m=None):
    m=m or n
    if n==0: yield (); return
    for k in range(min(n,m),0,-1):
        for r in parts(n-k,k): yield (k,)+r
def T(l): return tuple(sum(1 for x in l if x>i) for i in range(l[0])) if l else ()
isB=lambda l:all(c%2==0 for p,c in Counter(l).items() if p%2==0)
isC=lambda l:all(c%2==0 for p,c in Counter(l).items() if p%2==1)
def dom(a,b):                                   # a >= b
    s=t=0
    for i in range(max(len(a),len(b))):
        s+=a[i] if i<len(a) else 0; t+=b[i] if i<len(b) else 0
        if s<t: return False
    return True
def collapse(l,ok):                              # largest partition below l of the given type
    c=[p for p in parts(sum(l)) if ok(p) and dom(l,p)]; m=[p for p in c if all(dom(p,q) for q in c)]; assert len(m)==1; return m[0]
def dBC(r):                                      # B_n -> C_n: remove one box from the smallest part, C-collapse, transpose, C-collapse
    r=list(r); r[-1]-=1; r=tuple(x for x in r if x); return collapse(T(collapse(r,isC)),isC)
def dimB(l): N=sum(l); t=T(l); return N*(N-1)//2-(sum(x*x for x in t)-sum(1 for x in l if x%2))//2
def dimC(l): N=sum(l); t=T(l); return N*(N+1)//2-(sum(x*x for x in t)+sum(1 for x in l if x%2))//2
def flav(r):
    c=Counter(r); t=a=0; big=[]
    for p,m in c.items():
        if p%2:
            if m==2: t+=1
            elif m==3: a+=1
            elif m==4: a+=2
            elif m>4: big.append(m)
        elif m==2: a+=1
        elif m==4: big.append(5)
        elif m>4: big.append('sp%d'%(m//2))
    return t,a,big
def table(n):
    R=[r for r in parts(2*n+1) if isB(r)]; o={}
    for r in R: o.setdefault(dBC(r),[]).append((r,isB(T(r)),n*n-dimB(r)//2,flav(r)))
    return o
def dmet(r):                                     # C_n -> C_n, metaplectic dual: transpose, add a box to the first row, remove one from the last row, C-collapse
    t=list(T(r)); t[0]+=1; t[-1]-=1; return collapse(tuple(x for x in t if x),isC)
def flavC(r):                                    # centraliser of rho in sp(n): number of u(1) and su(2), and one larger factor: b sp(2)=so(5), s3 sp(3), ...
    c=Counter(r); t=a=0; big=''
    for p,m in c.items():
        if p%2==0: t+=m==2; a+={3:1,4:2}.get(m,0); big+='b' if m==5 else ''; assert m<6
        elif m==2: a+=1
        else: big+='b' if m==4 else 's%d'%(m//2)
    return t,a,big
def metaplectic(n):
    """T_rho[USp'(2n)]: lambda -> [(rho, h, flavour)] for all partitions rho of sp(n)"""
    o={}
    for r in parts(2*n):
        if isC(r): o.setdefault(dmet(r),[]).append((r,n*n-dimC(r)//2,flavC(r)))
    return o
def fastC(l):
    """collapse(l,isC) for long partitions: the largest odd part with odd multiplicity gives one box to the next part that is smaller by two or more"""
    l=list(l)+[0]
    while True:
        c=Counter(x for x in l if x); bad=[p for p in c if p%2 and c[p]%2]
        if not bad: return tuple(x for x in l if x)
        p=max(bad); i=max(k for k,x in enumerate(l) if x==p); j=min(k for k in range(i+1,len(l)) if l[k]<p-1); l[i]-=1; l[j]+=1
def bothdata(n):
    """for any n: orbit of sp(n) -> {(h, number of u(1), number of su(2), larger factors)} for all rho of so(2n+1) and of sp(n) that are dual to it; factors: N for so(N), 100+k for sp(k)"""
    o={}; big=lambda c,sp: tuple(sorted(5 if m==4 else 100+m//2 for p,m in c.items() if p%2==sp and m>3)+sorted(m for p,m in c.items() if p%2!=sp and m>4))
    for r in parts(2*n+1):
        if not isB(r): continue
        l=list(r); l[-1]-=1; l=fastC(T(fastC(tuple(x for x in l if x)))); t,a,_=flav(r); o.setdefault(l,set()).add((n*n-dimB(r)//2,t,a,tuple(sorted(big(Counter(r),0)))))
    for r in parts(2*n):
        if not isC(r): continue
        l=list(T(r)); l[0]+=1; l[-1]-=1; l=fastC(tuple(x for x in l if x)); c=Counter(r); t=sum(p%2==0 and m==2 for p,m in c.items()); a=sum({3:1,4:2}.get(m,0) if p%2==0 else m==2 for p,m in c.items()); o.setdefault(l,set()).add((n*n-dimC(r)//2,t,a,tuple(sorted(big(c,1)))))
    return o
def runs():
    """all data (rank D, h, number of u(1), number of su(2), larger factor: N for so(N), 100+k for sp(k)) of both sets, with the orbits: one search each"""
    o={}
    for n in (3,4,5):
        for lam,L in table(n).items():
            for r,s,h,(t,a,big) in L:
                if lam[0]>1: o.setdefault((dimC(lam)//2,h,t,a,int(big[0]) if big else 0),[]).append((lam,'so'))
        for lam,L in metaplectic(n).items():
            for r,h,(t,a,b) in L:
                if lam[0]>1: o.setdefault((dimC(lam)//2,h,t,a,{'':0,'b':5,'s3':103,'s4':104,'s5':105}[b]),[]).append((lam,'sp'))
    return o
def runname(k): return 'R%d_%d_%d%d_%d'%k
if __name__=='__main__':
    import sys
    if sys.argv[1:]==['runs']:
        for k in sorted(runs()): print(*k,runname(k),' '.join('%s:%s'%(w,','.join(map(str,l))) for l,w in runs()[k]))
        sys.exit()
    for n in (3,4,5):
        o=table(n); print('sp',n)
        for l in sorted(o,key=dimC): print('  ',l,'D',dimC(l)//2,'|',' ; '.join('%s %s h=%d u1^%d su2^%d %s'%(r,'special' if s else 'NOT special',h,f[0],f[1],f[2] or '') for r,s,h,f in sorted(o[l],key=lambda x:x[2])))
        o=metaplectic(n); print('   partitions of %d, metaplectic dual'%(2*n))
        for l in sorted(o,key=dimC): print('  ',l,'D',dimC(l)//2,'|',' ; '.join("%s h=%d u1^%d su2^%d %s"%(r,h,f[0],f[1],{'b':'sp(2)'}.get(f[2],f[2])) for r,h,f in sorted(o[l],key=lambda x:x[1])))
