"""Every quiver of quivers.json, with the lattice copies stated there, against the Hilbert series of its orbit to all orders in t; then the ring for the double cover of (4,2,1^6)"""
from sp6 import *
from quivers import copies as lattice
bad=n=0
for r in load():
    for i,q in enumerate(r['quivers']):
        n+=1; ok=values(q['N'],q['E'],q['sh'])==orbit(r['target']); bad+=not ok; print('%-26s no. %d  %s'%(short(r['lam']),i+1,'equal' if ok else 'DIFFERENT'),flush=True)
print('double cover of (4,2,1^6):',values(nodes('d2 d2 c2 d3 c1 c2 c1 c1 d2 c1 d1 c1 c1'),edges('0-2 2-3 3-4 3-5 5-1 0-6 6=7 7-8 8-9 9-10 8-11 11=12 12-1'),lattice('0'*13+' '+'1'*13))==cover('sp6_4.2.1.1.1.1.1.1~0'))
print(n,'quivers,',bad,'different from the orbit')
