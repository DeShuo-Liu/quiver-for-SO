"""Section 5 of the note: for every orbit lambda of sp(6) all partitions rho of so(13) and (metaplectic dual) of sp(6) that are dual to it, with h = 36 - dim(O_rho)/2 and the flavour algebra (the
centraliser of rho), the dimensions of the vector spaces of the chain T_rho[SO(13)], and its nodes Sp(k) with the number of half-hypermultiplets above 4k (a good node needs 4k+2).
For rho of sp(6) the rank of the chain is 6 less than D, so it is not the right theory even apart from its bad nodes.
usage: python3 dual_data.py          the table
       python3 dual_data.py runs     the different data (rank, h, number of u(1) and su(2), larger factors) with the orbits: one run of search/exact12p.cpp for each"""
from sp6 import *
from dual_partitions import parts,isB,isC,T,Counter,dimB,dimC,fastC,flav,flavC,bothdata
def chain(rho,kind):
    """dimensions of the vector spaces: node i has the dimension (sum of the first i columns of rho) - i, and an Sp node an even one.  so: the odd nodes are Sp, sp: the even ones"""
    N=sum(rho); t=T(rho); v=[]; s=0
    for i in range(1,N+1):
        s+=t[i-1] if i<=len(t) else 0; x=s-i
        if (i%2==1)==(kind=='so') and x%2: x-=1
        if x<=0:
            if i>=len(t): break
            x=max(x,0)
        v.append(x)
    return v
def nodesSp(rho,v,kind):
    w=Counter(rho); return [(x//2,(v[i-2] if i>1 else 0)+(v[i] if i<len(v) else 0)+w[i]-2*x) for i,x in enumerate(v,1) if (i%2==1)==(kind=='so') and x]
def duals():
    """{lambda: [(kind, rho, h)]}"""
    o={}
    for r in parts(13):
        if isB(r): l=list(r); l[-1]-=1; l=fastC(T(fastC(tuple(x for x in l if x)))); o.setdefault(l,[]).append(('so',r,36-dimB(r)//2))
    for r in parts(12):
        if isC(r): l=list(T(r)); l[0]+=1; l[-1]-=1; l=fastC(tuple(x for x in l if x)); o.setdefault(l,[]).append(('sp',r,36-dimC(r)//2))
    return o
fl=lambda t,a,b: ' + '.join(['so%d'%x if x<100 else 'sp%d'%(x-100) for x in b if x]+(['su2' if a==1 else '%d su2'%a] if a else [])+(['u1' if t==1 else '%d u1'%t] if t else [])) or 'none'
if __name__=='__main__':
    R=load(); B=bothdata(6)
    if sys.argv[1:]==['runs']:
        o={}
        for l,S in B.items():
            if l[0]>1:
                for h,t,a,b in S: o.setdefault((dimC(l)//2,h,t,a,tuple(b)),[]).append(l)
        for (D,h,t,a,b),L in sorted(o.items(),key=lambda x:(x[0][1],x[0])): print('R%d_%d_%d%d_%s'%(D,h,t,a,'.'.join(str(x) for x in b if x) or '0'),' rank %d, h = %d, flavour %s:  '%(D,h,fl(t,a,b)),' '.join(map(short,L)))
        print(len(o),'different data'); sys.exit()
    d=duals(); big=small=0; no=[]
    for r in sorted(R,key=lambda r:r['D']):
        print('%s  D = %d%s%s'%(short(r['lam']),r['D'],'' if r['special'] else ', not special','' if not r['quivers'] else ', has a quiver')); m=[]
        for kind,rho,h in d.get(r['lam'],[]):
            v=chain(rho,kind); s=nodesSp(rho,v,kind); rk=sum(x//2 for x in v); assert rk==r['D']-(6 if kind=='sp' else 0) and all(e==0 for k,e in s); m.append(max([k for k,e in s] or [0]))
            print('    rho = %-28s of %s  h = %2d   chain %-32s %s'%(short(rho),'so(13)' if kind=='so' else 'sp(6) ',h,' '.join(map(str,v)),' '.join('Sp(%d)%+d'%x for x in s)))
        if not m: print('    no dual partition')
        elif not r['quivers']:
            a=[max(k for k,e in nodesSp(x[1],chain(x[1],'so'),'so')) for x in d[r['lam']] if x[0]=='so']; big+=bool(a) and min(a)>2; small+=not a; no+=[short(r['lam'])] if a and min(a)<=2 else []
    print('orbits without a quiver: %d have a rho of so(13) and a node Sp(k) with k > 2 in every such chain, %d have a chain with k <= 2 only: %s; %d have only a rho of sp(6)'%(big,len(no),' '.join(no),small))
