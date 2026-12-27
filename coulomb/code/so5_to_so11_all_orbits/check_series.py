"""Every quiver of quivers.json, with the lattice copies and the reflection stated there, against its orbit to all orders in t (ao.py).  The triple-edge quiver with
fluxes in Z and Z+-1/3 is compared through t^24 here, and to all orders in ../so8_all_orbits/so8_fine.py."""
import paths
from fractions import Fraction as F
from ao import run,orb,P,inv
from allorders import series
from copies import Copy                                                       # ../fine_fluxes
from quivers import load
LARGER={(7,(3,2,2)):(2,2,2,2),(11,(3,2,2,2,2)):(2,)*6}                         # the normalisation is the closure of an orbit of so(N+1)
J=[];W=[];third=[]
for r in load():
    for i,q in enumerate(r['quivers']):
        if q['kind']=='third': third.append((r,i,q)); continue
        J.append((q['N'],q['E'],q['sh'],(0,sum(1<<k for k in q['ortho'])) if q['ortho'] else (0,))); W.append((r,i))
bad=0
for (r,i),v in zip(W,run(J)):
    n=len(v[0]); s=tuple(sum(c[m][k] for c in v for m in range(n))*inv(n)%P for k in (0,1)); k=(r['n'],r['lam']); o=tuple(orb(r['lam']))
    if k in LARGER: assert o==tuple(orb(LARGER[k]))
    if s!=o: bad+=1; print('DIFFERENT',k,'no.',i+1)
print(len(J),'quivers,',bad,'different from the orbit')
for r,i,q in third:
    K=12; v=[0]*(K+1)
    for x in (F(0),F(1,3),F(2,3)): v=[a+b for a,b in zip(v,Copy(q['N'],q['E'],(x,F(0))).series(K))]
    print('so(%d) %s no. %d, triple edge, fluxes in Z, Z+1/3 and Z-1/3: %s through t^%d'%(r['n'],r['lam'],i+1,'equal' if v==[int(a) for a in series(r['lam'],K)] else 'DIFFERENT',2*K))
