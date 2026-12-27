"""Every quiver of quivers.json, with the lattice copies stated there, against the Hilbert series of its orbit to all orders in t; then the Z2 quotient and the two double covers of section 5"""
import sys
from evaluate import *
from quivers import load,nodes,edges,copies as lattice
bad=n=0
for r in load():
    for i,q in enumerate(r['quivers']):
        if q['kind']=='exchange': continue
        n+=1; ok=values(q['N'],q['E'],q['sh'])==orbit(r['target']); bad+=not ok
        print('sp(%d) %-16s no. %d  %s'%(r['n'],str(r['lam']).replace(' ','').replace(',)',')'),i+1,'equal' if ok else 'DIFFERENT'),flush=True)
print(n,'quivers,',bad,'different from the orbit')
# (4,2,1,1) of sp(4): the paths (3,4) and (8,9) are exchanged.  In the second sum both paths have the same fluxes: one path stays, with k = 2, and its edges count twice
r=next(r for r in load() if r['lam']==(4,2,1,1)); q=r['quivers'][0]; N,E,sh=q['N'],q['E'],q['sh']; full=values(N,E,sh); a,b=q['paths']
keep=[i for i in range(len(N)) if i not in b]; pos={v:k for k,v in enumerate(keep)}; F=[(i,j,s) for i,j,s in E if i in pos and j in pos]
tw=values([N[i] for i in keep],[(pos[i],pos[j],s) for i,j,s in F],[tuple(s[i] for i in keep) for s in sh],k=[2 if i in a else 1 for i in keep],ek=[2 if i in a or j in a else 1 for i,j,s in F])
h=inv(2); print('(4,2,1,1): quiver = double cover:',full==cover('sp4_4.2.1.1~0'),'  half the sum of the two formulas = orbit:',tuple((x+y)*h%P for x,y in zip(full,tw))==orbit('sp4_4.2.1.1'))
for name,N,E,sh in (('sp5_4.2.1.1.1.1~0','c1 d3 c2 d2 c1 c1 d1 c1 d2 c2','0-1 1-2 2-3 3-4 4=5 5-6 5=7 7-8 8-9 9-1','0000000000 1111111111'),('sp4_4.2.1.1~0','d2[2] c2 d3 c1 c2 d2[2]','0-1 1-2 2-3 2-4 4-5','000000')):
    print('double cover',name,':',values(nodes(N),edges(E),lattice(sh))==cover(name))
