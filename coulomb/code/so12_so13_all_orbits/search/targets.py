"""Writes targets/T_<D>.txt for the search programs: one line per orbit of so(12) and so(13) of rank D, its name and the coefficients of the Hilbert series at
t^0, t^2, ..., t^16, from numerators_12_13.json."""
import os,sys
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
import paths12
from math import comb
from orbits12 import orbits
from allorders import numer
out=os.path.join(os.path.dirname(os.path.abspath(__file__)),'targets'); os.makedirs(out,exist_ok=True); T={}
for n in (12,13):
    for l in orbits(n):
        D,N=numer(l); T.setdefault(D,[]).append('so%d_%s '%(n,'.'.join(map(str,l)))+' '.join(str(sum(int(N[i])*comb(2*D-1+k-i,k-i) for i in range(min(k,len(N)-1)+1))) for k in range(9)))
for D,L in T.items(): open(os.path.join(out,'T_%d.txt'%D),'w').write('\n'.join(L)+'\n')
print(len(T),'files,',sum(map(len,T.values())),'orbits')
