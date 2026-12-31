"""python3 test_covers.py N K     functions on T*(G/P), G = SO(N), for all parabolics P.  Its image is the closure of an orbit lambda and the map onto it has a finite degree, so these are the functions on a cover of lambda.
test: the series is the chain of lambda in which some of the common reflections are not gauged; with none gauged one gets the universal SO(N)-cover."""
import sys,itertools
import quiver as Q
from series import chain_series,numerator,expand
def collapse(q):
    """largest partition of so type below q"""
    q=[x for x in q if x]
    while True:
        bad=[x for x in sorted(set(q),reverse=True) if x%2==0 and q.count(x)%2]
        if not bad: return tuple(q)
        x=bad[0]; i=max(j for j in range(len(q)) if q[j]==x); q=q+[0]; k=next(j for j in range(i+1,len(q)) if q[j]<x-1); q[i]-=1; q[k]+=1; q=sorted([y for y in q if y],reverse=True)
N,K=int(sys.argv[1]),int(sys.argv[2]); tot=good=0; deg={}
for M in range(N%2,N,2):
    if M==2: continue
    for ks in Q.partitions((N-M)//2):                               # Levi GL(k_1) x GL(k_2) x .. x SO(M)
        l=collapse([(1 if i<M else 0)+2*sum(k>i for k in ks) for i in range(N)]); D=Q.dimorb('so',l)//2
        h=[len(ks)-a for a,k in enumerate(ks) for _ in range(k)]; h+=[0]*(N//2-len(h)); s=expand(D,numerator('cotangent_series','so',N,h,D),K)
        g=len(Q.so_chain(l)[1]); labels=[x for x in itertools.product(*[range(1,j+3) for j in range(g)]) if sorted(set(y for y in x if y>1))==list(range(2,2+len(set(y for y in x if y>1))))]
        found=[x for x,c in zip(labels,chain_series([(l,K,x) for x in labels])) if c==s]; tot+=1; good+=bool(found)
        if not found: print('no match',ks,M,l); continue
        d=2**(g-len(set(y for y in found[0] if y>1))); deg[d]=deg.get(d,0)+1
        if d>1: print('  Levi GL%s x SO(%d), orbit %s, cover of degree %d'%(ks,M,l,d))
print('so(%d): %d cotangent bundles, %d reproduced through t^%d, degrees of the covers: %s'%(N,tot,good,2*K,deg),flush=True)
