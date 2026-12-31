"""The larger quivers of the search with double edges.  A quiver whose double edges separate a long part L from a short part S is the folding of the quiver L + S + S without double edges.  Its Coulomb
branch is taken to be  (sl) the closure of an sl(2n) orbit mu that meets sp(n) in the closure of lambda,  (sp) the closure or a cover of a larger orbit of sp(n), or  (up) the closure or a cover of the orbit
(lambda,1^2m) of sp(n+m), with the data of both kinds of rho for sp and up.  No other simple algebra has an involution that fixes sp(6).
usage: python3 parents.py all|ORBITS [sl|sp|up]   (ORBITS: 4.2.1.1.1.1.1.1,...)   one line for every case, the arguments of foldings.sh:  name DF D h t1 a1 s1 s2 ab
  DF rank of the folding (half the dimension of lambda);  D, h rank and dimension of the Higgs branch of the larger quiver;  t1, a1 number of u(1) and su(2);  s1, s2 larger factors: N for so(N), 100+k for
  sp(k), -m for su(m), 0 none;  ab largest number of nodes U(r) or SO(2) of the larger quiver, the rank of its symmetry"""
import os,sys; sys.path[:0]=[os.path.join(os.path.dirname(os.path.abspath(__file__)),*x) for x in (('..','..','sp3_to_sp5_all_orbits'),('..',))]
from dual_partitions import parts,isC,collapse,dimC,dom,bothdata
def slnu(mu):
    """rank, h and flavour S(prod U(m)) for the closure of the sl(N) orbit mu, m the differences of the parts"""
    N=sum(mu); T=[sum(1 for x in mu if x>i) for i in range(mu[0])]; m=[a-b for a,b in zip(mu,mu[1:]+(0,)) if a>b]; return (N*N-sum(t*t for t in T))//2,(sum(x*x for x in mu)-N)//2,m
DATA={}
def cases(L,kinds=('sl','sp','up')):
    """{(name, DF, D, h, t1, a1, s1, s2, ab): [(lambda, larger orbit)]}"""
    o={}
    for l in L:
        n=sum(l)//2; DF=dimC(l)//2
        if 'sl' in kinds:
            for mu in parts(2*n):
                if collapse(mu,isC)!=l: continue
                D,h,m=slnu(mu); big=sorted(6 if x==4 else -x for x in m if x>2)+[0,0]; k=(DF,D,h,len(m)-1,m.count(2),big[0],big[1]); o.setdefault(('sl%d_%d_%d_%d%d_%d.%d'%k,)+k+(2*n-1,),[]).append((l,mu))
        if 'sp' in kinds:
            for (D,h,t,a,b),v in runs().items():
                for l2,w in v:
                    if sum(l2)==2*n and l2!=l and dom(l2,l) and DF<D<2*DF: k=(DF,D,h,t,a)+b; x=o.setdefault(('sp%d_%d_%d_%d%d_%d.%d'%k,)+k+(n,),[]); x+=[] if (l,l2) in x else [(l,l2)]
        if 'up' in kinds:
            for m in range(1,2*n):
                l2=l+(1,)*(2*m); D=dimC(l2)//2; N=n+m
                if D>=2*DF: break
                if N not in DATA: DATA[N]=bothdata(N)
                for h,t,a,b in DATA[N].get(l2,()): b=(b+(0,0))[:2]; k=(DF,D,h,t,a)+b; x=o.setdefault(('up%d_%d_%d_%d%d_%d.%d'%k,)+k+(N,),[]); x+=[] if (l,l2) in x else [(l,l2)]
    return dict(sorted(o.items(),key=lambda z:(z[0][3],z[0][1])))
def runs():
    """the same data as dual_partitions.runs, for n = 6"""
    o={}
    for l,S in bothdata(6).items():
        if l[0]==1: continue
        for h,t,a,b in S: o.setdefault((dimC(l)//2,h,t,a)+((b+(0,0))[:2],),[]).append((l,''))
    return o
ALL=sorted([p for p in parts(12) if isC(p) and p[0]>1],key=dimC)
if __name__=='__main__':
    L=ALL if sys.argv[1]=='all' else [tuple(int(x) for x in w.split('.')) for w in sys.argv[1].split(',')]
    for k,v in cases(L,sys.argv[2:] or ('sl','sp','up')).items(): print(*k,'#',' '.join('%s<%s'%(','.join(map(str,a)),','.join(map(str,b))) for a,b in v))
