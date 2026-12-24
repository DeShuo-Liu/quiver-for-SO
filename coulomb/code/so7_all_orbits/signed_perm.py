"""Weyl groups as signed permutations: list them, and expand 1/det(1 - x w)."""
import itertools
def signed_perms(r):
    for p in itertools.permutations(range(r)):
        for s in itertools.product((1,-1),repeat=r): yield p,s
def det_poly(p,s):
    """cycles of the signed permutation: det(1-x w) = prod (1 - sign * x^len)"""
    r=len(p); seen=[0]*r; out=[]
    for i in range(r):
        if seen[i]: continue
        j=i; L=0; sg=1
        while not seen[j]: seen[j]=1; sg*=s[j]; j=p[j]; L+=1
        out.append((L,sg))
    return out
def inv_series(cyc,K):
    c=[0]*(K+1); c[0]=1
    for L,sg in cyc:
        for i in range(L,K+1): c[i]+=sg*c[i-L]
    return c
