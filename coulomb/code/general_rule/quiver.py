"""Coulomb quiver of any nilpotent orbit closure of so(N) or sp(n), read off from the partition.

  python3 quiver.py so 5,2,2,1        the quiver of one orbit of so(10)
  python3 quiver.py sp 4,1,1          the quiver of one orbit of sp(3)
  python3 quiver.py so all 12         all nonzero orbits of so(12);   python3 quiver.py sp all 6   all of sp(6)

Rule.  Write the partition with its zeros, l_1 >= ... >= l_N >= 0 (N = 2n for sp(n)), and s_i = (l_1-1)+...+(l_i-1).  There is one node in every gap i between l_i and l_{i+1}.
so(N), r = floor(s_i/2)
   gap in the middle of a pair of equal even entries      Sp(r)
   gap between equal odd entries                          Sp(r)[2]                 (the same as SO(2r+1))
   every other gap                                        SO(2r)[f]                f = l_i - l_{i+1} - number of odd ones among l_i, l_{i+1}
   The SO nodes between two consecutive odd entries l_a > l_b are O nodes with one common reflection.
sp(n)
   i odd                                                  Sp(ceil(s_i/2))          at a most singular point of its Coulomb branch (the finite factor T_k)
   i even, between equal even entries                     SO(s_i+1)                (s_i is even here)
   i even, in the middle of a pair of equal odd entries   SO(s_i+1)^-              (s_i is odd here; ^- means that the reflection is fixed to -1)
   every other even i                                     SO(s_i)
   Boxes: every SO(M) sees 2M half-hypermultiplets and every Sp(k) sees 4k.
   The SO nodes between two consecutive even entries l_a > l_b with a even are O nodes with one common reflection (zeros are even entries).
Neighbours are joined by ordinary edges, nodes of rank 0 are left out, all fluxes are integers, [f] is a box with f half-hypermultiplets.
The chain is printed with gap 1 at the right end.  O, O', O'' are different common reflections.  A star marks an orbit that is not special."""
import sys
from collections import Counter
def partitions(n,mx=None):
    mx=n if mx is None else mx
    if n==0: yield (); return
    for a in range(min(n,mx),0,-1):
        for p in partitions(n-a,a): yield (a,)+p
def ok(alg,p): return all(m%2==0 for a,m in Counter(p).items() if (a%2==0)==(alg=='so'))
def transpose(p): return tuple(sum(1 for x in p if x>j) for j in range(p[0])) if p else ()
def special(alg,p): return ok('so' if alg=='so' and sum(p)%2 else 'sp',transpose(p))
def dimorb(alg,p):
    """complex dimension of the orbit"""
    N=sum(p); q=sum(c*c for c in transpose(p)); o=sum(1 for a in p if a%2); return (N*(N-1)-q+o)//2 if alg=='so' else (N*(N+1)-q-o)//2
def orbits(alg,N): return sorted((p for p in partitions(N) if ok(alg,p) and p[0]>1),key=lambda p:(dimorb(alg,p),p))
def entries(l): N=sum(l); return list(l)+[0]*(N-len(l))
def between(L,parity):
    """pairs a < b of consecutive positions (counted from 1) of entries of the given parity with different values"""
    e=[i+1 for i,x in enumerate(L) if x%2==parity]; return [(a,b) for a,b in zip(e,e[1:]) if L[a-1]>L[b-1]]
def sums(L):
    s=[0]
    for x in L: s.append(s[-1]+x-1)
    return s
def so_chain(l):
    """{gap: [type, size, box]}, [gaps with one common reflection, ...]"""
    L=entries(l); N=len(L); s=sums(L); node={}
    for i in range(1,N-1):
        a,b=L[i-1],L[i]; r=s[i]//2
        if r==0: continue
        if s[i]%2: node[i]=['Sp',r,0]
        elif a==b and a%2: node[i]=['Sp',r,2]
        else: node[i]=['SO',2*r,a-b-a%2-b%2]
    return node,[g for g in (tuple(i for i in range(a,b) if i in node and node[i][0]=='SO') for a,b in between(L,1)) if g]
def sp_chain(l):
    L=entries(l); N=len(L); s=sums(L); node={}; size=[0]*(N+1)
    for i in range(1,N): size[i]=2*((s[i]+1)//2) if i%2 else s[i]+(s[i]%2 or (L[i-1]==L[i] and L[i]%2==0))
    for i in range(1,N):
        f=2*size[i]-size[i-1]-size[i+1]; node[i]=['Sp',size[i]//2,f] if i%2 else ['SO-' if s[i]%2 else 'SO',size[i],f]
    return node,[g for g in (tuple(i for i in range(a,b) if i%2==0) for a,b in between(L,0) if a%2==0) if g]
def chain(alg,l):
    assert ok(alg,l),'not a partition of an orbit of '+alg
    return (so_chain if alg=='so' else sp_chain)(tuple(l))
def text(node,G):
    mark={i:k for k,g in enumerate(G) for i in g}; out=[]
    for i in sorted(node,reverse=True):
        t,r,f=node[i]; t='O'+"'"*mark[i] if i in mark else t; out.append('%s(%d)%s'%(t.rstrip('-'),r,'^-' if t[-1]=='-' else '')+('[%d]'%f if f else ''))
    return ' - '.join(out)
def quiver(alg,l): return text(*chain(alg,l))
if __name__=='__main__':
    if len(sys.argv)<3 or sys.argv[1] not in ('so','sp'): print(__doc__); sys.exit()
    alg=sys.argv[1]
    if sys.argv[2]=='all': L=orbits(alg,int(sys.argv[3])*(1 if alg=='so' else 2))
    else: L=[tuple(sorted((int(x) for x in sys.argv[2].split(',')),reverse=True))]
    for l in L: print('%-34s D = %-3d %s'%('('+','.join(map(str,l))+')'+('' if special(alg,l) else ' *'),dimorb(alg,l)//2,quiver(alg,l)))
