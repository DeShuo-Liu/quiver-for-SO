"""Coulomb quivers of any nilpotent orbit closure of so(N) or sp(n), read off from the partition.

  python3 quiver.py so 5,2,2,1        the quivers of one orbit of so(10)
  python3 quiver.py sp 4,1,1          the quivers of one orbit of sp(3)
  python3 quiver.py so all 12         all nonzero orbits of so(12);   python3 quiver.py sp all 6   all of sp(6)
  python3 quiver.py so 3,1,1,1,1 mixed          also the quivers that mix the two rules (mixed.py): only for (2,2,1,..,1), (3,1,..,1) of so(N) and (2,1,..,1) of sp(n)

Rule 1 gives a chain of SO and Sp nodes for every orbit.  Rule 2 gives a quiver of U nodes, for sp(n) and so(2n+1) with a double edge, for (2^2k,1^m), (3,2^2k,1^m) of so(N) and (2^k,1^(2n-2k)) of sp(n).
It is printed below the chain.

Rule 1.  Write the partition with its zeros, l_1 >= ... >= l_N >= 0 (N = 2n for sp(n)), and s_i = (l_1-1)+...+(l_i-1).  There is one node in every gap i between l_i and l_{i+1}.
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
The chain is printed with gap 1 at the right end.  O, O', O'' are different common reflections.  A star marks an orbit that is not special.

Rule 2.  Keep the left half of the sl(N) quiver of l: the nodes U(s_i) with l_i - l_{i+1} flavours in the gaps i = 1,...,n, where n = floor(N/2).  Close its end:
sp(n),    (2^k,1^(2n-2k))              U(s_1) - ... - U(s_{n-1}) <= U(s_n)
so(2n+1), (2^2k,1^m) and (3,1^(N-3))   U(s_1) - ... - U(s_{n-1}) => U(s_n/2)
so(2n),   (2^2k,1^m) and (3,1^(N-3))   U(s_1) - ... - U(s_{n-2}) with two legs U((s_{n-1}-d)/2)[l_{n-1}-l_n] and U((s_{n-1}+d)/2)[l_{n-1}+l_n-2],  d = l_n-1
so(N),    (3,2^2k,1^m), k > 0          the quiver of (2^(2k+2),1^m) of so(N+1), divided by the reflection of the last coordinate:
                                       N even: only fluxes with an even sum on the last node;   N odd, m > 0: exchange of the two legs gauged;   N odd, m = 0: nothing to divide
so(2n), n odd, also (3^2,2^(n-3))      U(2)[1] - U(3) - ... - U(n-1) with two legs U((n-1)/2) and U((n+1)/2)[2]   (not from the sl(N) quiver)
Here [f] means f flavours of a U node.  An arrow points to the short node, the edge is 1/2 sum |2 m_long - m_short|.  All fluxes are integers."""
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
def folded(alg,l):
    """rule 2: (nodes, edges, set of nodes whose fluxes have an even sum or None, are the two legs exchanged?), or None if the orbit has no such quiver.
    nodes ('u', rank, flavours); edges (i, j, '-' or '>' or '<'), the arrow points to the short node"""
    l=tuple(l); N=sum(l); n=N//2; k2=l.count(2); m=l.count(1)
    if alg=='so' and l[0]==3 and k2 and len(l)==1+k2+m: nd,ed,_,_=folded('so',(2,)*(k2+2)+(1,)*m); return (nd,ed,{len(nd)-1},False) if N%2==0 else (nd,ed,None,m>0)
    row=[(i,i+1,'-') for i in range(n-1)]; fork=row[:-2]+[(n-3,n-2,'-'),(n-3,n-1,'-')]
    if alg=='so' and N==2*n and n%2 and n>1 and l==(3,3)+(2,)*(n-3): return [('u',i+1,int(i==1)) for i in range(1,n-1)]+[('u',(n-1)//2,0),('u',(n+1)//2,2)],fork,None,False
    if not (l[0]<=2 or alg=='so' and l[0]==3 and len(l)==1+m) or N<(2 if alg=='sp' else 5): return None
    L=entries(l); s=sums(L); f=lambda i:L[i-1]-L[i]
    if alg=='sp': return [('u',s[i],f(i)) for i in range(1,n+1)],row[:-1]+[(i,j,'<') for i,j,_ in row[-1:]],None,False
    if N%2: return [('u',s[i],f(i)) for i in range(1,n)]+[('u',s[n]//2,f(n))],row[:-1]+[(i,j,'>') for i,j,_ in row[-1:]],None,False
    d=L[n-1]-1; return [('u',s[i],f(i)) for i in range(1,n-1)]+[('u',(s[n-1]-d)//2,L[n-2]-L[n-1]),('u',(s[n-1]+d)//2,L[n-2]+L[n-1]-2)],fork,None,False
def folded_text(q):
    nd,ed,even,ex=q; w=['U(%d)%s'%(r,'[%d]'%f if f else '') for _,r,f in nd]
    if len(ed)>1 and ed[-1][0]==ed[-2][0]: out=' - '.join(w[:-2])+' - {'+w[-2]+', '+w[-1]+'}'
    else: out=w[0]+''.join({'-':' - ','>':' => ','<':' <= '}[k]+w[j] for i,j,k in ed)
    return out+('   (only fluxes with an even sum on the last node)' if even else '')+('   (exchange of the two legs gauged)' if ex else '')
if __name__=='__main__':
    if len(sys.argv)<3 or sys.argv[1] not in ('so','sp'): print(__doc__); sys.exit()
    alg=sys.argv[1]
    if sys.argv[2]=='all': L=orbits(alg,int(sys.argv[3])*(1 if alg=='so' else 2))
    else: L=[tuple(sorted((int(x) for x in sys.argv[2].split(',')),reverse=True))]
    for l in L:
        print('%-34s D = %-3d %s'%('('+','.join(map(str,l))+')'+('' if special(alg,l) else ' *'),dimorb(alg,l)//2,quiver(alg,l)))
        q=folded(alg,l)
        if q: print('%42s %s'%('',folded_text(q)))
        if sys.argv[-1]=='mixed':
            import mixed
            for w in mixed.quivers(alg,l): print('%42s %s'%('',mixed.text(w)))
