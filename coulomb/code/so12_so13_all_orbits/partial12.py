"""What the full allowed lattice gives for the quivers that sum only a part of it.
(3,2^2,1^5) of so(12), no. 2: every group of copies that contains the two that are summed (exact series of the copies from ../fine_fluxes/copies.py, through t^12).
(2^6,1) of so(13) and (3,2^4,1) of so(12): the copy with half-odd fluxes, and the integer copy without the reflection or the condition of an even sum."""
import paths12,orbits12
from fractions import Fraction as F
import copies                                                                 # ../fine_fluxes; here also for odd powers of t
from allorders import series
from quivers12 import load
from final import text
src=open(copies.__file__).read(); a="return None if any(y for i,y in enumerate(v) if i%X) else v[::X]"; assert a in src
ns={'__name__':'copies_all'}; exec(compile(src.replace(a,"return X,v"),'copies_all','exec'),ns); allowed,Copy=ns['allowed'],ns['Copy']
K=6; REF={tuple(int(x) for x in series(l,K)):'so(%d) %s'%(sum(l),l) for l in [(3,2,2,1,1,1,1,1),(2,2,2,2,1,1,1,1,1),(2,)*6+(1,),(3,2,2,2,2,1)]}
def values(N,E,x):
    X,c=Copy(N,E,x).series(K); return {F(2*i,X):v for i,v in enumerate(c) if v}
def show(v):
    ev=tuple(v.get(F(2*k),0) for k in range(K+1)); odd={str(k):y for k,y in sorted(v.items()) if k.denominator>1 or k%2}
    return ' '.join(map(str,ev))+('' if odd else '  = '+REF.get(ev,'?'))+('   other powers of t: '+', '.join('%s t^%s'%(y,k) for k,y in list(odd.items())[:4])+', ...' if odd else '')
if __name__=='__main__':
    for r in load():
        for i,q in enumerate(r['quivers']):
            if q['allowed'] in (None,len(q['sh'])): continue
            N,E,sh=q['N'],q['E'],q['sh']; A=[tuple(x) for x in allowed([('u',1,f) if (T,k)==('d',1) else (T,k,f) for T,k,f in N],E,{})]
            print('so(%d) %s no. %d%s: %s'%(r['n'],r['lam'],i+1,' ('+q['kind']+')' if q['kind'] else '',text(N,E,sh))); S={x:values(N,E,x) for x in A if all(z.denominator<=2 or N[j][0] in 'ua' for j,z in enumerate(x))}
            print('    allowed copies: %d%s'%(len(A),'' if len(S)==len(A) else ', %d of them on real nodes with other fluxes'%(len(A)-len(S))))
            base={tuple(F(z,2) for z in s) for s in sh}; add=lambda x,y:tuple((a+b)%1 for a,b in zip(x,y))
            def close(G):
                G=set(G)
                while True:
                    H=G|{add(x,y) for x in G for y in G}
                    if H==G: return frozenset(G)
                    G=H
            subs={close(base)}; todo=list(subs)
            while todo:
                g=todo.pop()
                for x in S:
                    if x not in g:
                        h=close(g|{x})
                        if h not in subs and h<=set(S): subs.add(h); todo.append(h)
            for g in sorted(subs,key=len):
                v={}
                for x in g:
                    for k,y in S[x].items(): v[k]=v.get(k,0)+y
                print('    %d copies, fluxes in Z+%s: %s'%(len(g),'/'.join(sorted({str(z) for x in g for z in x})),show(v)))
