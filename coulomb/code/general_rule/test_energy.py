"""random test: V + boxes + edges of the chain of quiver.py equals sum_{x>=1} sum_{n=1}^{N-1} (c_{n+1}(x)-c_n(x))^2, c_n(x) = number of fluxes of node n with |m| >= x"""
import sys,random
import quiver as Q
from quiver import partitions,ok
rng=random.Random(1); tot=good=0
for N in range(4,17):
    for l in partitions(N):
        if not ok('so',l) or l[0]==1: continue
        node,G=Q.so_chain(tuple(l))
        for _ in range(20):
            m={i:[rng.randrange(-4,5) for _ in range(node[i][1] if node[i][0]=='Sp' else node[i][1]//2)] for i in node}; E=0
            for i,(t,r,f) in node.items():
                a=m[i]; E+=-2*sum(abs(x+y)+abs(x-y) for k,x in enumerate(a) for y in a[:k])-(4*sum(map(abs,a)) if t=='Sp' else 0)+f*sum(map(abs,a))
                if i+1 in node: E+=sum(abs(x+y)+abs(x-y) for x in a for y in m[i+1])
            c=lambda n,x:sum(abs(y)>=x for y in m.get(N-n,[]))
            F=sum((c(n+1,x)-c(n,x))**2 for x in range(1,5) for n in range(1,N)); tot+=1; good+=E==F
print('energy: %d of %d random flux choices agree (all nonzero orbits of so(4) to so(16))'%(good,tot))
