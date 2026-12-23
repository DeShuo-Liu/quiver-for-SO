"""Two quivers from the literature that are not chains.
1. arXiv:2603.22433, table 11:  U(1)-U(2)-U(3) with two legs U(2)[1] exchanged by a gauged S2               -> (3,2^2,1^2)
2. arXiv:2603.22433, table 8:   U(1)-U(2)[1]-U(2)-U(2) with one adjoint hypermultiplet on the last node      -> (3,1^6)
Direct sums over all integer fluxes with |m| <= B; exponents are 2 Delta, the power of t."""
import itertools,sys
from collections import defaultdict,Counter
from jm import hseries
def run(K,B):
    def ser(m,p=1):                                                    # classical factor of U(r) at flux m with t^2 -> t^(2p), in powers of t^2
        c=[1]+[0]*K
        for k in Counter(m).values():
            for d in range(1,k+1):
                for i in range(p*d,K+1): c[i]+=c[i-p*d]
        return c
    P={r:[m for m in itertools.product(range(B,-B-1,-1),repeat=r) if all(m[i]>=m[i+1] for i in range(r-1))] for r in (1,2,3)}
    S={(m,p):ser(m,p) for r in P for m in P[r] for p in (1,2)}
    vec=lambda m:-2*sum(abs(a-b) for a,b in itertools.combinations(m,2))
    bif=lambda m,q:sum(abs(a-b) for a in m for b in q)
    size=lambda m:sum(map(abs,m))
    def mult(A,C):
        R=defaultdict(int)
        for e,v in A.items():
            for f,w in C.items(): R[e+f]+=v*w
        return R
    def attach(q,r,f,inner=None,p=1,adj=0):                            # sum over a U(r)[f] node attached to flux q, with what hangs on it
        R=defaultdict(int)
        for m in P[r]:
            e=p*(vec(m)*(1-adj)+bif(m,q)+f*size(m)); X=inner[m] if inner else {0:1}
            for g,v in X.items():
                for i,x in enumerate(S[m,p]):
                    if x and e+g+2*i<=2*K+60: R[e+g+2*i]+=v*x
        return R
    # 1. wreathed quiver
    U2={m:attach(m,1,0) for m in P[2]}; H=defaultdict(int)
    for q in P[3]:
        tr=attach(q,2,0,U2); lo=min(tr); leg=attach(q,2,1); l0=min(leg); v=vec(q)
        tr={e:x for e,x in tr.items() if v+e+2*l0<=2*K}; leg={e:x for e,x in leg.items() if v+lo+e+l0<=2*K}
        if not tr: continue
        two=mult(leg,leg)
        for e,x in attach(q,2,1,p=2).items(): two[e]+=x
        for e,x in mult(tr,{e:x for e,x in two.items() if v+lo+e<=2*K}).items():
            for i,y in enumerate(S[q,1]):
                if v+e+2*i<=2*K: H[v+e+2*i]+=x*y
    assert all(x%2==0 for x in H.values()); w=[H[2*k]//2 for k in range(K+1)]
    # 2. adjoint loop
    last={m:attach(m,2,0,adj=1) for m in P[2]}; mid={m:attach(m,2,0,last) for m in P[2]}; H=defaultdict(int)
    for m in P[2]:
        for e,x in mult(U2[m],mid[m]).items():
            for i,y in enumerate(S[m,1]):
                z=vec(m)+size(m)+e+2*i
                if z<=2*K: H[z]+=x*y
    return w,[H[2*k] for k in range(K+1)]
if __name__=='__main__':
    K=int(sys.argv[1])
    for B in (K+1,K+2): w,l=run(K,B); print('B =',B,' wreathed',w,' loop',l,flush=True)
    print('(3,2^2,1^2)',list(hseries('so',(3,2,2,1,1),K)),'\n(3,1^6)    ',list(hseries('so',(3,1,1,1,1,1,1),K)))
