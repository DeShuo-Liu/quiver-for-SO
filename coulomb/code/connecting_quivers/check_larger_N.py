"""(2^4,1^(N-8)) of so(N): the moves T1, E2, A1 and then basic moves lead from the chain of rule 1 to the quiver of rule 2.          python3 check_larger_N.py [N ...]"""
import sys,time
from chains import *; from joined import joined
from multiprocessing import Pool
def job(N): t0=time.time(); return 'so(%d)  (2^4,1^%d)  rank %d: after T1, %sA1 the chain of rule 1 differs from the quiver of rule 2 by the basic moves %s   (%.1f s)'%(N,N-8,2*(N-9)+8,'E2, ' if N>12 else '',joined(path(N).theory(),theory(rule2(N)),50),time.time()-t0)
if __name__=='__main__':
    with Pool() as p:
        for x in p.imap(job,[int(x) for x in sys.argv[1:]] or range(12,19)): print(x,flush=True)
