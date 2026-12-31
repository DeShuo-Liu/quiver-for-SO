"""Every quiver of quivers.json, with the lattice copies, the reflection or the even flux sum stated there, against its orbit to all orders in t."""
import paths12,orbits12
from ao import run,orb,P,inv
from even12 import even
from quivers12 import load
if __name__=='__main__':
    J=[];W=[];bad=0;n=0
    for r in load():
        for i,q in enumerate(r['quivers']):
            n+=1
            if q['kind']=='even':
                if tuple(even(q['N'],q['E'],q['sh'],q['even']))!=tuple(orb(r['lam'])): bad+=1; print('DIFFERENT',r['n'],r['lam'],'no.',i+1)
                continue
            J.append((q['N'],q['E'],q['sh'],(0,sum(1<<k for k in q['ortho'])) if q['ortho'] else (0,))); W.append((r,i))
    for (r,i),v in zip(W,run(J)):
        m=len(v[0]); s=tuple(sum(c[a][k] for c in v for a in range(m))*inv(m)%P for k in (0,1))
        if s!=tuple(orb(r['lam'])): bad+=1; print('DIFFERENT',r['n'],r['lam'],'no.',i+1)
    print(n,'quivers,',bad,'different from the orbit')
