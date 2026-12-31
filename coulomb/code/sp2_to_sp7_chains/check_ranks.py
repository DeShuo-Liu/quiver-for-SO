"""Compares the node numbers of the rule (rule.py) with a random matrix of each orbit: r_j = pairs of nonzero eigenvalues of its sp(j) block, k_j = half the dimension of the reduced space at step j.
Expected: r_j = floor(N_j/2), one less where the reflection of SO(N_j) is fixed, and k_j = the rank of the j-th Sp node.   usage: python3 check_ranks.py n [seed]"""
import sys
from rule import *
n=int(sys.argv[1]); seed=int(sys.argv[2]) if len(sys.argv)>2 else 1; ok=0; L=orbits(n)
for l in L:
    r,k=block_data(l,seed); nodes,refl=chain(l); fix={j for g,t in refl if t=='fixed' for j in g}
    e=[nodes[2*j-1][1]//2-(j in fix) for j in range(1,n)]; q=[nodes[2*j][1] for j in range(n)]; ok+=(r,k)==(e,q)
    if (r,k)!=(e,q): print(l,'matrix',r,k,'rule',e,q)
    assert sum(r)+sum(k)==half_dim(l)
print('sp(%d): %d of %d orbits agree'%(n,ok,len(L)))
