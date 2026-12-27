"""Writes all_quivers.txt and orbit_series.txt, in the numbering of the note.  usage: python3 textlists.py folder"""
import sys,os,json
from math import comb
from quivers import load,text,NM
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=sys.argv[1] if len(sys.argv)>1 else HERE
R=load(); SER=json.load(open(os.path.join(HERE,'numerators.json')))
def pp(lam): return '('+','.join(map(str,lam))+')'
SYM={'-':' - ','=':' =(x2)= '}
def show(q):
    if q['kind'] in ('loop','exchange'):
        half=[any(s[i] for s in q['sh']) for i in range(len(q['N']))]
        o='nodes '+', '.join('%d %s%s%s'%(i+1,NM[T](r),"'" if half[i] else '','[%d]'%f if f else '') for i,(T,r,f) in enumerate(q['N']))+'; edges '+', '.join('%d%s%d'%(i+1,s,j+1) for i,j,s in q['E'])
        if q['kind']=='exchange': a,b=q['paths']; o+='; divided by the Z2 that exchanges the nodes %s with %s'%(','.join(str(x+1) for x in a),','.join(str(x+1) for x in b))
        return o
    return text(q)
if __name__=='__main__':
    c=0
    with open(os.path.join(OUT,'all_quivers.txt'),'w') as f:
        print("""Coulomb quivers for the nilpotent orbit closures of sp(3), sp(4), sp(5) (sp(n) = usp(2n)): plain list, same numbers as in sp3_to_sp5_all_orbits_quivers.pdf

[f]       box: f half-hypermultiplets, or f flavours on a U(r) node
-         ordinary edge
=         ordinary edge counted twice
=>, <=    double edge, the arrow points to the short node (=3> triple edge); (x2) counted twice
+A2       hypermultiplet in the second antisymmetric representation on this node
'         nodes with a prime can have half-odd fluxes, all together
{ , }     further legs of the node before the bracket
*         non-special orbit;   +  closure not normal, the quiver gives its normalisation
[k of n]  k of n allowed lattice copies are summed (no entry: all of them)
lit.      number of the reference in the note
""",file=f)
        for r in R:
            print('sp(%d) %s%s%s   D = %d'%(r['n'],pp(r['lam']),'' if r['special'] else ' *','' if r['normal'] else ' +',r['D']),file=f)
            if not r['quivers']: print('       no quiver found',file=f)
            for k,q in enumerate(r['quivers']):
                c+=q['kind']!='exchange'; print('  %3d  %s%s%s'%(k+1,show(q),'' if q['allowed']==len(q['sh']) else '   [%d of %d]'%(len(q['sh']),q['allowed']),'   lit. '+q['lit'] if q['lit'] else ''),file=f)
        print('\n%d different quivers, and one quiver divided by a Z2'%c,file=f)
    assert c==32
    with open(os.path.join(OUT,'orbit_series.txt'),'w') as f:
        print("""Hilbert series of the closures of the nilpotent orbits of sp(3), sp(4), sp(5) (for a closure that is not normal, marked +: of its normalisation).
H(t) = N(x)/(1-x)^(2D) with x = t^2.  N(x) is given by its coefficients, constant term first.  Then the first coefficients of H at t^0, t^2, t^4, ...
Computed from the resolution of the orbit closure, without any quiver.
""",file=f)
        for r in R:
            D,N=SER[r['target']]; assert D==r['D']; N=[int(a) for a in N]
            while N[-1]==0: N.pop()
            h=[sum(N[i]*comb(2*D-1+k-i,k-i) for i in range(min(k,len(N)-1)+1)) for k in range(6)]; assert h[1]==r['n']*(2*r['n']+1) or not r['normal'],(r['lam'],h)
            print('sp(%d) %s%s   D = %d\n    N: %s%s\n    H: %s ...'%(r['n'],pp(r['lam']),'' if r['normal'] else ' +',D,' '.join(map(str,N)),'   (palindromic)' if N==N[::-1] else '   (not palindromic)',' '.join(map(str,h))),file=f)
    print('written',c)
