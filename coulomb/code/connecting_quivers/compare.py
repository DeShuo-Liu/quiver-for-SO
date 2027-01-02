"""Comparison of the quivers of every closure that has more than one:   number of nodes, visible Cartan charges (one for every U(r) or SO(2) node), dimension of the Higgs branch H - V of the quivers that are
ordinary gauge theories (edges '-' and '=' only, no reflection, no special lattice).          python3 compare.py"""
from load import *
from collections import Counter,defaultdict
from fractions import Fraction as Fr
DIM={'d':lambda r:r*(2*r-1),'b':lambda r:r*(2*r+1),'c':lambda r:r*(2*r+1),'u':lambda r:r*r}; FUND={'d':lambda r:2*r,'b':lambda r:2*r+1,'c':lambda r:2*r,'u':lambda r:r}
def charges(q): return sum(T in 'ua' or (T=='d' and r==1 and not (q.get('reflection') and True)) for T,r,f in nodes(q['nodes']))
def higgs(q):
    """H - V, or None.  Node type 'a': U(r) with an adjoint hypermultiplet; 'e': Sp(r) with an antisymmetric one.  '=': two hypermultiplets"""
    if q.get('kind') in ('third','refl','even') or q.get('reflection') or q.get('even') is not None: return None
    N=nodes(q['nodes']); H=Fr(0); V=0
    for T,r,f in N:
        if T=='e': return None
        if T=='a': V+=r*r; H+=r*r+r*f
        else: V+=DIM[T](r); H+=Fr(FUND[T](r)*f,1 if T=='u' else 2)
    for i,j,s in edges(q['edges']):
        if s not in '-=': return None
        A,B=['u' if N[k][0]=='a' else N[k][0] for k in (i,j)]; so=A in 'db' and B in 'db'; sp=A=='c' and B=='c'
        if s=='-' and (so or sp): return None
        d=FUND[A](N[i][1])*FUND[B](N[j][1]); H+=Fr(d,1 if 'u' in (A,B) else 2)*(2 if s=='=' else 1)
    return H-V
if __name__=='__main__':
    for r in load():
        Q=r['quivers']
        if len(Q)<2: continue
        n=[len(nodes(q['nodes'])) for q in Q]; c=[charges(q) for q in Q]; g=defaultdict(list)
        for i,q in enumerate(Q):
            x=higgs(q)
            if x is not None: g[str(x)].append(i+1)
        print('%s(%d) %-26s dim %2d  %3d quivers  nodes %d-%d  visible charges %d-%d   Higgs branch: %s'%(r['alg'],r['n'],str(list(r['partition'])).replace(' ',''),2*r['D'],len(Q),min(n),max(n),min(c),max(c),
            '; '.join('dim_H %s for %s'%(k,('no. '+','.join(map(str,v))) if len(v)<8 else '%d quivers'%len(v)) for k,v in sorted(g.items())) or 'no ordinary gauge theory'))
