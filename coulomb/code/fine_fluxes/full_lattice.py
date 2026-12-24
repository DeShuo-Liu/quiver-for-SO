"""The full flux lattice of every quiver in the so(7), so(8) and so(9) notes: all copies, with any fractions, on which every root and every weight of the matter
is an integer (copies.allowed), next to the copies that the note sums.

usage: python3 full_lattice.py > full_lattice.log"""
import sys,os,importlib.util
from fractions import Fraction as F
from copies import allowed
H=os.path.dirname(os.path.abspath(__file__))
def load(folder,name):
    d=os.path.join(H,'..',folder); sys.path.insert(0,d); s=importlib.util.spec_from_file_location(name,os.path.join(d,name+'.py')); m=importlib.util.module_from_spec(s); s.loader.exec_module(m); sys.path.pop(0); return m
if __name__=='__main__':
    m8=load('so8_all_orbits','so8_all'); rows=[]
    for tag,m in (('so7',load('so7_all_orbits','so7_all')),('so8',m8)):
        for k in ('TABLE','MORE'): rows+=[(tag,)+r for r in getattr(m,k)]
    for lam,q,e,opt in load('so9_all_orbits','so9_all').TABLE: rows.append(('so9',lam,'',q,[(i,i+1,k) for i,k in enumerate(e or '-'*(len(q)-1))],opt))
    part=0
    for tag,lam,name,q,e,opt in rows:
        S={tuple(F(z,2) for z in s) for s in opt.get('shifts',[(0,)*len(q)])}
        box={i:2 for i,(T,r,f) in enumerate(q) if f and any(s[i] for s in S)}         # a box on a node with half-odd fluxes: drawn at the end of a double edge
        A=set(allowed(q,e,box)); assert S<=A; full=S==A; part+=not full; den=max(z.denominator for x in A for z in x)
        print('%s %-10s %-78s sums %d of %d copies%s%s'%(tag,''.join(map(str,lam)),m8.show(q,e),len(S),len(A),'' if full else '   <-- a part of the lattice',', fluxes in Z/%d'%den if den>2 else ''))
    print('%d quivers, %d of them with a part of the allowed lattice'%(len(rows),part))
