"""Writes all_quivers.txt and orbit_series.txt, in the numbering of the note."""
import os
import paths12
from quivers12 import load
from orbits12 import numers
from allorders import numer
from final import text
from math import comb
def pp(lam): return '('+','.join(map(str,lam))+')'
def show(q):
    s=text(q['N'],q['E'],q['sh'])
    for a,b in (("'a","'"),("'b","''"),("'c","'''")): s=s.replace(a,b)
    if q['kind']=='refl': s+='   (common reflection on nodes %s: S(%s))'%(', '.join(str(i+1) for i in q['ortho']),'x'.join('O(%d)'%(2*q['N'][i][1]) for i in q['ortho']))
    if q['kind']=='even': s+='   (the fluxes of the node U(%d) at the short end have an even sum)'%q['N'][q['even']][1]
    if q['box']: s+='   (the box of a primed node is at the end of a double edge and has half this number there)'
    return s
if __name__=='__main__':
    from build12 import copies,lam_tex                                       # note/build12.py
    R=load(); c=0
    with open(os.path.join(paths12.HERE,'all_quivers.txt'),'w') as f:
        print("""Coulomb quivers for all nilpotent orbit closures of so(12) and so(13): plain list, same numbers as in so12_so13_all_orbits_quivers.pdf

[f]       box: f half-hypermultiplets, or f flavours on a U(r) node
-         ordinary edge
=         ordinary edge counted twice
=>, <=    double edge, the arrow points to the short node
+adj      adjoint hypermultiplet on this node
' , '' and '''   nodes with one prime can have half-odd fluxes, all together; nodes with two or three primes likewise, independently
{ , }     further legs of the node before the bracket
*         non-special orbit;   +  closure not normal, the quiver gives its normalisation
[k of n]  k of n allowed lattice copies are summed (no entry: all of them)
lit.      number of the reference in the note, or 'rule'
""",file=f)
        for r in R:
            print('so(%d) %s%s%s   D = %d'%(r['n'],pp(r['lam']),'' if r['special'] else ' *','' if r['normal'] else ' +',r['D']),file=f)
            for k,q in enumerate(r['quivers']): c+=1; print('  %3d  %s%s%s'%(k+1,show(q),'   [%s]'%copies(q) if copies(q) else '','   lit. '+q['lit'] if q['lit'] else ''),file=f)
        print('\n%d different quivers'%c,file=f)
    with open(os.path.join(paths12.HERE,'orbit_series.txt'),'w') as f:
        print("""Hilbert series of the closures of the nilpotent orbits of so(12) and so(13) (for a closure that is not normal, marked +: of its normalisation).
H(t) = N(x)/(1-x)^(2D) with x = t^2.  N(x) is given by its coefficients, constant term first; it is palindromic.  Then the first coefficients of H at t^0, t^2, t^4, ...
Computed from the resolution G x_P n_2 of the orbit closure, without any quiver (orbits12.py).
""",file=f)
        for r in R:
            D,N=numer(r['lam']); assert D==r['D']; N=[int(a) for a in N]; assert N==N[::-1]
            h=[sum(N[i]*comb(2*D-1+k-i,k-i) for i in range(min(k,len(N)-1)+1)) for k in range(6)]; assert h[1]==r['n']*(r['n']-1)//2
            print('so(%d) %s%s   D = %d\n    N: %s\n    H: %s ...'%(r['n'],pp(r['lam']),'' if r['normal'] else ' +',D,' '.join(map(str,N)),' '.join(map(str,h))),file=f)
    print(c,'quivers')
