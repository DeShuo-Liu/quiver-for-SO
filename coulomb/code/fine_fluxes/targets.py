"""Exact Hilbert series through t^6 of all nilpotent orbits of so(5) to so(17) with rank 4 to 13, one file T_<D>.txt for each rank D = half the complex dimension.
usage: python3 targets.py"""
import os,sys
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(H,'..','so8_all_orbits'))
from jm import partitions,ok,dimorb,hseries,special
D={}
for N in range(5,18):
    for p in sorted(partitions(N)):
        d=dimorb('so',p)//2 if ok('so',p) else 0
        if 4<=d<=13: D.setdefault(d,[]).append('so%d_%s%s %s\n'%(N,'.'.join(map(str,p)),'' if special('so',p) else '*',' '.join(map(str,hseries('so',p,3)))))
for d in D: open(os.path.join(H,'T_%d.txt'%d),'w').writelines(D[d])
