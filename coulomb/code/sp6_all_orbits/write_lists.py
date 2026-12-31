"""Writes all_quivers.txt and orbit_series.txt, in the numbering of the note.  usage: python3 write_lists.py"""
from sp6 import *
from quivers import NM
from math import comb
def ring(q): return 'nodes '+', '.join('%d %s%s%s'%(i+1,NM[T](r),"'" if any(s[i] for s in q['sh']) else '','[%d]'%f if f else '') for i,(T,r,f) in enumerate(q['N']))+'; edges '+', '.join('%d%s%d'%(i+1,s,j+1) for i,j,s in q['E'])
R=load(); n=0
with open(os.path.join(HERE,'all_quivers.txt'),'w') as f:
    print("""Coulomb quivers for the nilpotent orbit closures of sp(6) = usp(12): plain list, same numbers as in sp6_all_orbits_quivers.pdf

[f]       box: f half-hypermultiplets, or f flavours on a U(r) node
-         ordinary edge
=         ordinary edge counted twice
=>, <=    double edge, the arrow points to the short node
'         nodes with a prime can have half-odd fluxes, all together
{ , }     further legs of the node before the bracket
*         non-special orbit;   +  closure not normal, the quiver gives its normalisation (nonnormal.py: the closure of (3,3,1^6) itself)
[k of n]  k of n allowed lattice copies are summed (no entry: all of them)
lit.      number of the reference in the note
""",file=f)
    for r in R:
        print('%s%s%s   D = %d'%(short(r['lam']),'' if r['special'] else ' *','' if r['normal'] else ' +',r['D']),file=f)
        if not r['quivers']: print('       no quiver found',file=f)
        for k,q in enumerate(r['quivers']):
            n+=1; print('  %3d  %s%s%s'%(k+1,ring(q) if q['kind']=='loop' else text(q),'' if q['allowed']==len(q['sh']) else '   [%d of %d]'%(len(q['sh']),q['allowed']),'   lit. '+q['lit'] if q['lit'] else ''),file=f)
    print('\n%d different quivers for %d of the %d orbits'%(n,sum(bool(r['quivers']) for r in R),len(R)),file=f)
with open(os.path.join(HERE,'orbit_series.txt'),'w') as f:
    print("""Hilbert series of the closures of the nilpotent orbits of sp(6) (for a closure that is not normal, marked +: of its normalisation).
H(t) = N(x)/(1-x)^(2D) with x = t^2.  N(x) is given by its coefficients, constant term first.  Then the first coefficients of H at t^0, t^2, t^4, ...
Computed from the resolution of the orbit closure, without any quiver (orbit_series.py).
""",file=f)
    for r in R:
        D,N=SER[r['target']]; assert D==r['D'] and N==N[::-1]; h=[sum(N[i]*comb(2*D-1+k-i,k-i) for i in range(min(k,len(N)-1)+1)) for k in range(6)]; assert h[1]==78
        print('%s%s   D = %d\n    N: %s\n    H: %s ...'%(short(r['lam']),'' if r['normal'] else ' +',D,' '.join(map(str,N)),' '.join(map(str,h))),file=f)
print(n,'quivers written')
