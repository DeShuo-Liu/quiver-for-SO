"""Kraft-Procesi: which orbit closures of so(9) are not normal?  Minimal degenerations, common rows and columns removed; type e = (2n,2n) > (2n-1,2n-1,1,1) with sign +."""
from jm import *
def T(l): return tuple(sum(1 for x in l if x>i) for i in range(l[0])) if l else ()
L=[l for l in partitions(9) if ok('so',l)]
def geq(a,b): return all(sum(a[:i])>=sum(b[:i]) for i in range(1,10))
def reduce(a,b):
    a=list(a);b=list(b);eps=1
    while a and b and a[0]==b[0]: a.pop(0);b.pop(0)
    while True:                                  # common first columns
        a=[x for x in a if x];b=[x for x in b if x]
        if a and b and len(a)==len(b): a=[x-1 for x in a];b=[x-1 for x in b];eps=-eps
        else: break
    return tuple(x for x in a if x),tuple(x for x in b if x),eps
for a in L:
    for b in L:
        if a!=b and geq(a,b) and not any(c not in(a,b) and geq(a,c) and geq(c,b) for c in L):
            x,y,e=reduce(a,b); m=x[0] if x else 0
            bad=e==1 and len(x)==2 and x[0]==x[1] and x[0]%2==0 and y==(x[0]-1,x[0]-1,1,1)
            print('%-22s > %-22s codim %2d  -> %s > %s sign %+d %s'%(a,b,dimorb('so',a)-dimorb('so',b),x,y,e,'TYPE e: not normal' if bad else ''))
