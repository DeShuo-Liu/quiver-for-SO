"""Writes all_quivers.txt and orbit_series.txt, in the numbering of the note."""
import paths
from quivers import load
from build import copies                                                     # note/build.py
from final import text
from allorders import numer
from math import comb
R=load()
LOOPTXT={6:"SO(2)' - Sp(1)' =(x2)= Sp(1)' - SO(2)', and one more SO(2)' joined to both Sp(1)'",10:"SO(2)' - Sp(1)' - SO(4)' - Sp(2)', and a closed loop Sp(2)' - SO(4)' - Sp(1)' - SO(2)' - back to the same Sp(2)'"}
def show(n,q):
    if q['kind']=='loop': return LOOPTXT[n]
    if q['kind']=='third': return 'U(3) =3> U(2)[1], U(3) fluxes in Z, Z+1/3, Z-1/3'
    s=text(q['N'],q['E'],q['sh']).replace("'a","'").replace("'b","''")
    if q['kind']=='refl': s+='   (common reflection on nodes %d and %d: S(O(%d)xO(%d)))'%(q['ortho'][0]+1,q['ortho'][1]+1,2*q['N'][q['ortho'][0]][1],2*q['N'][q['ortho'][1]][1])
    if q['box']: s+='   (the box of a primed node is at the end of a double edge and has half this number there)'
    return s
def pp(lam): return '('+','.join(map(str,lam))+')'
if __name__=='__main__':
    out=paths.HERE; c=0; import os
    with open(os.path.join(out,'all_quivers.txt'),'w') as f:
        print("""Coulomb quivers for all nilpotent orbit closures of so(5) to so(11): plain list, same numbers as in so5_to_so11_all_orbits_quivers.pdf

[f]       box: f half-hypermultiplets, or f flavours on a U(r) node
-         ordinary edge
=         ordinary edge counted twice
=>, <=    double edge, the arrow points to the short node (=3> triple edge)
+adj      adjoint hypermultiplet on this node
' and ''  nodes with one prime can have half-odd fluxes, all together; nodes with two primes likewise, independently
{ , }     further legs of the node before the bracket
*         non-special orbit;   +  closure not normal, the quiver gives its normalisation
[k of n]  k of n allowed lattice copies are summed (no entry: all of them)
lit.      number of the reference in the note, or 'rule'
""",file=f)
        for r in R:
            n,lam=r['n'],r['lam']; print('so(%d) %s%s%s   D = %d'%(n,pp(lam),'' if r['special'] else ' *','' if r['normal'] else ' +',r['D']),file=f)
            if r['same_as']:
                x=next(x for x in R if [x['n'],list(x['lam'])]==r['same_as']); print('    the same %d quivers as (%s) of so(%d), no. 2 is the chain'%(len(x['quivers']),','.join(map(str,x['lam'])),x['n']),file=f); continue
            first=(n,lam)==(7,(3,2,2))                                       # its 18 quivers are those of (3,1,1,1,1,1) of so(8), listed there
            for k,q in enumerate(r['quivers'][:1] if first else r['quivers']):
                c+=1; l=q['lit']; print('  %3d  %s%s%s'%(k+1,show(n,q),'   [%s]'%copies(q) if copies(q) else '','   lit. '+l if l else ''),file=f)
            if first: print('       the other 17 are those of (3,1,1,1,1,1) of so(8)',file=f)
        print('\n%d different quivers'%(c-1),file=f)
    assert c==270
    with open(os.path.join(out,'orbit_series.txt'),'w') as f:
        print("""Hilbert series of the closures of the nilpotent orbits of so(5) to so(11) (for a closure that is not normal, marked +: of its normalisation).
H(t) = N(x)/(1-x)^(2D) with x = t^2.  N(x) is given by its coefficients, constant term first.  Then the first coefficients of H at t^0, t^2, t^4, ...
Computed from the resolution G x_P n_2 of the orbit closure, without any quiver.
""",file=f)
        for r in R:
            D,N=numer(r['lam']); assert D==r['D']; N=[int(a) for a in N]
            while N[-1]==0: N.pop()
            h=[sum(N[i]*comb(2*D-1+k-i,k-i) for i in range(min(k,len(N)-1)+1)) for k in range(6)]; assert h[1]==r['n']*(r['n']-1)//2 or not r['normal']
            print('so(%d) %s%s   D = %d\n    N: %s%s\n    H: %s ...'%(r['n'],pp(r['lam']),'' if r['normal'] else ' +',D,' '.join(map(str,N)),'   (palindromic)' if N==N[::-1] else '   (not palindromic)',' '.join(map(str,h))),file=f)
