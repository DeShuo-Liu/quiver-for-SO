"""Used by all scripts of this folder: the list of quivers (quivers.json), the orbit series (numerators.json, covers.json) and the programs of ../sp3_to_sp5_all_orbits.
load()       one record for every orbit, with the notation of ../sp3_to_sp5_all_orbits/quivers.py
values(...)  the monopole formula of a quiver at two points of the field with 2^61-1 elements, without a cutoff on the fluxes (../sp3_to_sp5_all_orbits/evaluate.py)
orbit(name)  the same two values for a closure, name = 'sp6_3.3.1.1.1.1.1.1';  cover(name) for a cover, name = 'sp6_4.2.1.1.1.1.1.1~0'"""
import os,sys,json,subprocess
HERE=os.path.dirname(os.path.abspath(__file__)); OLD=os.path.join(HERE,'..','sp3_to_sp5_all_orbits'); sys.path.append(OLD)
if not os.path.exists(OLD+'/evaluate'): subprocess.run(['g++','-O3','-march=native','-fopenmp','-o',OLD+'/evaluate',OLD+'/evaluate.cpp'],check=True)
import evaluate,quivers
from evaluate import values,copies,series,add,P,V1,V2,MM,inv
from quivers import nodes,edges,text
quivers.FILE=os.path.join(HERE,'quivers.json'); load=quivers.load
SER=json.load(open(os.path.join(HERE,'numerators.json'))); COV=json.load(open(os.path.join(HERE,'covers.json'))); evaluate.SER=SER
orbit=evaluate.orbit
def cover(name): return tuple(COV[name]['points'])
def short(lam): return '('+','.join(map(str,lam))+')'
def as_c(N,E):
    """SO(2r+1) with box f = Sp(r) with box f+2, the box of each neighbour is raised by one"""
    N=[list(x) for x in N]
    for i,(T,r,f) in enumerate(N):
        if T=='b':
            N[i]=['c',r,f+2]
            for a,b,s in E:
                if i in (a,b): assert s=='-'; N[b if a==i else a][2]+=1
    return [tuple(x) for x in N],E
