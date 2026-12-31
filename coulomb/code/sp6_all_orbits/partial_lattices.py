"""Section 4 of the note: for every quiver the lattice copies on which all roots and all matter fields have integer charges (../fine_fluxes/copies.py), and what the sum over all of them gives"""
from sp6 import *
sys.path.insert(0,os.path.join(HERE,'..','fine_fluxes'))
from fractions import Fraction as F
from math import lcm
import copies as CP
known={cover(w):'cover '+w for w in COV}; known.update({orbit(w):'closure '+w for w in SER}); known[tuple(inv(pow(1-pow(v,MM//2,P),12,P)) for v in (V1,V2))]='C^12'; part=0
for r in load():
    for k,q in enumerate(r['quivers']):
        A=sorted(tuple(F(x)%1 for x in s) for s in CP.allowed(q['N'],q['E'],{})); S=[tuple(F(x,2) for x in s) for s in q['sh']]; assert set(S)<=set(A) and len(A)==q['allowed']
        if len(A)==len(S): print('%-26s no. %d: all %d allowed copies'%(short(r['lam']),k+1,len(A))); continue
        Q=lcm(*[x.denominator for s in A for x in s]); part+=1
        print('%-26s no. %d: %d of %d allowed copies; the sum of all of them is %s'%(short(r['lam']),k+1,len(S),len(A),known.get(add(copies(q['N'],q['E'],[tuple(int(x*Q) for x in s) for s in A],Q=Q)),'not known')))
print(part,'quivers sum only a part of the allowed copies')
