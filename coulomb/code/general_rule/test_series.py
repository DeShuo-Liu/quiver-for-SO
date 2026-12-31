"""python3 test_series.py K file.json ...    chain of quiver.py against the exact orbit series of so(N) through t^(2K)"""
import sys,json,time
import quiver as Q
from series import chain_series,expand
K=int(sys.argv[1])
for f in sys.argv[2:]:
    t=time.time(); A={tuple(map(int,k.split('.'))):v for k,v in json.load(open(f)).items()}; L=sorted(A,key=lambda l:(sum(l),l)); R=chain_series([(l,K,None) for l in L]); bad=[l for l,r in zip(L,R) if r!=expand(*A[l],K)]
    N=sorted({sum(l) for l in L}); assert all(set(l for l in L if sum(l)==n)==set(Q.orbits('so',n)) for n in N)
    print('so(%d)%s: all %d nonzero orbits, through t^%d, different: %d  (%.0fs)'%(N[0],'' if len(N)==1 else ' to so(%d)'%N[-1],len(L),2*K,len(bad),time.time()-t),*bad,flush=True)
