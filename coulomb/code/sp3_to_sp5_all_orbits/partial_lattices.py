"""Section 4 of the note: for every quiver the lattice copies on which all roots and all matter fields have integer charges (../fine_fluxes/copies.py), and what the sum gives if more of them
are included than in the list.  A copy is a class in Q/Z for each node.  Series through t^4 (powers of t), and the name if the sum equals a known space to all orders."""
import os,sys
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','fine_fluxes'))
from fractions import Fraction as F
from math import lcm
import copies as CP
from evaluate import *
from quivers import load
known={}
for w in SER: known.setdefault(orbit(w),[]).append(w)
for w in COV: known.setdefault(cover(w),[]).append('double cover of '+w.split('~')[0])
for n in (3,4,5): known.setdefault(tuple(inv(pow(1-pow(v,MM//2,P),2*n,P)) for v in (V1,V2)),[]).append('C^%d'%(2*n))
def closure(G,b):
    T=set(G); x=b
    while x not in G: T|={tuple((p+q)%1 for p,q in zip(x,s)) for s in G}; x=tuple((p+q)%1 for p,q in zip(x,b))
    return frozenset(T)
part=0
for r in load():
    for k,q in enumerate(r['quivers']):
        if q['kind']=='exchange': continue
        N,E=q['N'],q['E']; A=CP.allowed([('c' if T=='e' else T,a,f) for T,a,f in N],[(i,j,{'R':'>','L':'<'}.get(s,s)) for i,j,s in E],{}); A=sorted(tuple(F(x)%1 for x in s) for s in A)
        S=[tuple(F(x,2) for x in s) for s in q['sh']]; assert set(S)<=set(A) and len(A)==q['allowed'],(r['lam'],k)
        if len(A)==len(S): continue
        part+=1; print('sp(%d) %s no. %d: %d of %d copies'%(r['n'],str(r['lam']).replace(' ',''),k+1,len(S),len(A)))
        Q=lcm(*[x.denominator for s in A for x in s]); B=[tuple(int(x*Q) for x in s) for s in A]; v=copies(N,E,B,Q=Q); t=series(N,E,B,2,Q,4); todo=[frozenset(S)]; seen=set(todo)
        while todo:
            G=todo.pop(0)
            for b in A:
                H2=closure(G,b) if b not in G else G
                if H2 in seen: continue
                seen.add(H2); todo.append(H2); I=[A.index(s) for s in H2]; c=[sum(t[i][j] for i in I) for j in range(9)] if not any(isinstance(t[i],str) for i in I) else None
                print('    + (%s): %d copies, %s  %s'%(' '.join(map(str,b)),len(H2),' + '.join('%s t^%s'%(x,F(j,2)) if j else str(x) for j,x in enumerate(c) if x) if c else 'other powers of t',', '.join(known.get(add([v[i] for i in I]),['not in the list of known spaces']))))
print(part,'quivers sum only a part of the allowed copies')
