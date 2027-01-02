"""python3 test_folded.py so 5 13 ;  python3 test_folded.py sp 2 7       rule 2 (quiver.folded) for all orbits that have such a quiver, against the exact series, to all orders in t (values at two points)
python3 test_folded.py so 3,3,2,2,2,2                                 one orbit"""
import sys,time
import quiver as Q
from allorders import folded_values,exact
alg=sys.argv[1]; tot=bad=0; one=tuple(int(x) for x in sys.argv[2].split(',')) if ',' in sys.argv[2] else None
for n in [sum(one)//(1 if alg=='so' else 2)] if one else range(int(sys.argv[2]),int(sys.argv[3])+1):
    N=n if alg=='so' else 2*n; L=[one] if one else [l for l in Q.orbits(alg,N) if Q.folded(alg,l)]
    for l in L:
        t=time.time(); q=Q.folded(alg,l); assert sum(x[1] for x in q[0])==Q.dimorb(alg,l)//2; r=folded_values([q])[0]; ok=None if r is None else r==exact(alg,l); tot+=ok is not None; bad+=ok is False
        print('%s(%d) %-28s %-90s %s  %.0fs'%(alg,n,l,Q.folded_text(q),{None:'not run (too large)',True:'equal',False:'DIFFERENT'}[ok],time.time()-t),flush=True)
print('compared: %d, different: %d'%(tot,bad))
