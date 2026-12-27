"""writes search_limits.txt: what was searched for every orbit, and with which bounds.  The table of the complete searches and the foldings come from searches.json.  usage: python3 limits.py folder"""
import json,os,sys
H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H,os.path.dirname(H)]
from dual_partitions import table,dimC,metaplectic,runname
from quivers import load
S=json.load(open(os.path.join(H,'searches.json'))); R=load(); pp=lambda l:'('+','.join(map(str,l))+')'
# over-balance per node / in total / number of double edges: trees double, loop double, trees triple, loop triple, trees quadruple
B={(2,1,1,1,1):['40/40/3']*5,(2,2,1,1):['16/16/5','14/14/4','16/16/5','14/14/4','16/16/5'],(2,2,2):['14/14/5','10/10/3','14/14/5','10/10/3','14/14/5'],(4,1,1):['12/12/5','8/8/2','12/12/5','8/8/2','12/12/5'],
   (3,3):['12/12/5','8/8/2','12/12/5','8/8/2','12/12/5'],(4,2):['10/10/4','8/8/1','8/8/4','6/6/2','8/8/4'],(6,):['40/40/5','24/24/3','20/20/4','8/8/1','--'],
   (2,1,1,1,1,1,1):['24/24/4','20/20/3','24/24/4','20/20/3','24/24/4'],(2,2,1,1,1,1):['12/12/5','8/8/2','12/12/5','8/8/2','12/12/5'],(2,2,2,1,1):['10/10/5','6/6/1','10/10/4','6/6/1','--'],
   (4,1,1,1,1):['8/8/3','6/6/0','8/8/3','--','--'],(2,2,2,2):['8/8/3','6/6/0','8/8/3','--','--'],(3,3,1,1):['8/8/2','4/6/0','6/6/2','--','--'],(4,2,1,1):['10/10/3','4/6/0','6/6/2','--','--'],
   (3,3,2):['6/6/2','4/4/0','6/6/2','--','--'],(4,2,2):['8/8/2','--','4/4/2','--','--'],(6,1,1):['8/8/2','--','4/4/2','--','--'],(4,4):['8/8/2','4/6/0','4/4/2','--','--'],(6,2):['4/4/2','--','4/4/1','--','--'],
   (8,):['8/8/1','--','6/6/1','--','--'],
   (2,)+(1,)*8:['16/16/5','14/14/4','16/16/5','14/14/4','16/16/5'],(2,2)+(1,)*6:['10/10/5','6/6/1','10/10/4','6/6/1','--'],(2,2,2,1,1,1,1):['8/8/3','4/4/1','6/6/2','4/4/1','--'],(4,)+(1,)*6:['8/8/3','--','6/6/2','--','--'],
   (2,2,2,2,1,1):['6/6/2','4/4/0','4/4/2','--','--'],(3,3,1,1,1,1):['6/6/1','--','4/4/1','--','--'],(2,)*5:['6/6/1','--','4/4/1','--','--'],(4,2,1,1,1,1):['6/6/1','--','4/4/1','--','--'],(3,3,2,1,1):['6/6/1','--','4/4/1','--','--'],
   (4,2,2,1,1):['4/4/1','--','4/4/1','--','--'],(3,3,2,2):['4/4/1','--','4/4/1','--','--'],(6,1,1,1,1):['4/4/1','--','4/4/1','--','--'],(6,2,1,1):['4/4/1']+['--']*4,(8,1,1):['4/4/1']+['--']*4}
for l in ((4,2,2,2),(4,4,1,1),(4,3,3),(4,4,2),(6,2,2),(5,5),(6,4),(10,)): B[l]=['2/2/1']+['--']*4
B[(8,2)]=['--']*5
fl=lambda f:' + '.join(['so%d'%b for b in f[2]]+(['%dsu2'%f[1] if f[1]>1 else 'su2'] if f[1] else [])+(['u1'] if f[0] else [])) or 'none'
key=lambda D,h,f:runname((D,h,f[0],f[1],int(f[2][0]) if f[2] else 0))
o=["""Limits of the searches behind sp3_to_sp5_all_orbits_quivers.pdf
================================================================

nodes          SO(2r), SO(2r+1), Sp(r), U(r), each with a box; in some runs also with one or two hypermultiplets in the adjoint, or for Sp(r) in the second antisymmetric representation ("loops on a node")
edges          ordinary, double, triple; an edge can be counted twice, except in table 1, where every multiplicity is allowed
over-balance   number of half-hypermultiplets (flavours for U(r)) above 4r+2 for Sp(r), 4r for SO(2r+1), 4r-2 for SO(2r), 2r for U(r).  Nodes below balance were not used
filter         agreement with the orbit through t^4, then through t^8, then to all orders, for every group of allowed lattice copies


1. Quivers without double or triple edges, special orbits
---------------------------------------------------------
Trees and quivers with one closed loop.  Data: dimension h and flavour algebra of the Higgs branch, from the dual partition rho of so(2n+1).  At most five nodes U(r) or SO(2).  Rank of U(r) at most 6, of
the other nodes at most 8.  No bound on the over-balance apart from h.  "tested" is half of the number of quivers built, because every quiver is built about twice.
"""]
o.append('%-18s %3s   %-14s %3s  %-16s %-16s %s'%('orbit','D','','h','flavour','tested','result'))
for r in R:
    t=table(r['n']).get(r['lam'],[])
    if not r['special'] or not t: continue
    x=sorted(t,key=lambda z:z[2]); two=S['Z2'].get(str(r['lam']),False) or r['lam'] in ((2,2)+(1,)*(2*r['n']-4),(2,2,2,2,1,1),(4,2,1,1))
    for k,z in enumerate(x):
        cover=len(x)==2 and k==0 or len(x)==1 and two; q=S['runs'].get(key(r['D'],z[2],z[3]))
        n=[p for p in r['quivers'] if all(s in '-=' for _,_,s in p['E']) and p['kind']!='exchange']
        res='--' if q is None else 'not finished' if not q[0] else S['cover'].get(str(r['lam']),'no match') if cover else ('no match' if not n else 'the %s of the list'%('quiver' if len(n)==1 else '%d quivers'%len(n)))
        o.append('%-18s %3d   %-14s %3d  %-16s %-16s %s'%(pp(r['lam']) if k==0 else '',r['D'],'double cover' if cover else 'closure',z[2],fl(z[3]),'--' if q is None or not q[0] else str(q[1]),res))
o.append("""

The same with the second set of data: dimension h and flavour algebra from a partition rho of sp(n) whose metaplectic dual is the orbit (dual_partitions.py).  Every quiver is compared with the closure
and all its covers, also with covers that have functions of odd degree.
""")
RES={'R4_0_00_0':'quiver 2 of the list, C^8 with all copies','R15_3_01_0':'only the ring of (3,3,1,1,1,1)','R9_9_00_103':'only the chain with so(7) symmetry (section 5 of the note)','R16_16_00_104':'only the chain with so(9) symmetry (section 5 of the note)','R25_25_00_105':'only the chain with so(11) symmetry (section 5 of the note)'}
FB={'':[],'b':['sp2'],'s3':['sp3'],'s4':['sp4'],'s5':['sp5']}
o.append('%-22s %3s   %-26s %3s  %-14s %-16s %s'%('orbit','D','rho of sp(n)','h','flavour','tested','result'))
for r in R:
    seen=[]
    for rho,h,(t,a,b) in sorted(metaplectic(r['n']).get(r['lam'],[]),key=lambda z:z[1]):
        k=runname((r['D'],h,t,a,{'':0,'b':5,'s3':103,'s4':104,'s5':105}[b])); q=S['runs'].get(k,[False,0]); f=' + '.join(FB[b]+(['%dsu2'%a if a>1 else 'su2'] if a else [])+(['u1'] if t else [])) or 'none'
        o.append('%-22s %3d   %-26s %3d  %-14s %-16s %s'%(pp(r['lam']) if not seen else '',r['D'],pp(rho),h,f,'as above' if k in seen else str(q[1]) if q[0] else 'not finished','' if k in seen or not q[0] else RES.get(k,'no match'))); seen.append(k)
o.append("""

2. Quivers with double and triple edges, all orbits
---------------------------------------------------
a/b/c: over-balance at most a on each node and at most b in total, at most c double edges (triple, quadruple edges: at most c edges that are not ordinary, at least one of them triple or quadruple).
These runs also contain the quivers with a single ordinary edge between two SO or two Sp nodes.  Boxes and double-counted edges that give a two-dimensional singularity which the closure does not have
were left out.  -- not run or not finished.
""")
o.append('%-22s %3s   %-10s %-10s %-10s %-10s %s'%('orbit','D','trees','one loop','trees','one loop','trees')); o.append('%-22s %3s   %-10s %-10s %-10s %-10s %s'%('','','double','double','triple','triple','quadruple'))
for r in R: b=B[r['lam']]; o.append('%-22s %3d   %-10s %-10s %-10s %-10s %s'%(pp(r['lam']),r['D'],*b))
o.append("""

3. Foldings: double edges between a long and a short part
---------------------------------------------------------
A quiver whose double edges separate a long part from a short part is the folding of a larger quiver without double edges that has the short part twice.  For every case, that is for every rank, h and
flavour algebra of the larger quiver, all its foldings of this kind were tested, without a bound on the over-balance.  Three kinds of larger quivers (search/gauge/parents.py):
  A  data of the sl(2n) orbits that meet sp(n) in the closure of the orbit
  B  data of the larger orbits of sp(n) and of their covers, for both kinds of rho
  C  data of the orbits (lambda,1^2m) of sp(n+m) and of their covers, for both kinds of rho and all m for which the long part has positive rank
The other simple algebras with an involution that fixes sp(n) are f4 (n=3) and e6 (n=4).  There the long part would have negative rank for every orbit (check_foldings.py).
The table gives the numbers of cases and of foldings tested.  A folding counts once for every choice of the long parts that get half-odd fluxes in the second copy.  All foldings that are trees;
"loop": also those with one closed loop.%s  For the cases of kind A with D >= 20 the quivers of U(r) nodes only were tested up to r = 10, and none has these data.
"""%('  "open": number of cases that are not finished.' if any(x[1]<x[0] for f in S['fold'].values() for x in f.values()) else ''))
o.append('%-20s %3s %10s %-13s %3s %10s %-13s %3s %10s %-13s %s'%('orbit','A','foldings','','B','foldings','','C','foldings','','result')); HIT=S['foldhit']
for r in R:
    f=S['fold'].get(str(r['lam']),{}); c=[]
    for t in ('sl','sp','up'):
        x=f.get(t); c+=['--','',''] if not x else [str(x[0]),str(x[3]),', '.join((['loop'] if x[2]==x[0] else [])+(['open %d'%(x[0]-x[1])] if x[1]<x[0] else []))]
    k=HIT.get(str(r['lam'])); o.append('%-20s %3s %10s %-13s %3s %10s %-13s %3s %10s %-13s %s'%((pp(r['lam']),)+tuple(c)+('no match' if not k else 'no. '+', '.join(map(str,k)),)))
o.append(open(os.path.join(H,'limits_tail.txt')).read())
open(os.path.join(sys.argv[1] if len(sys.argv)>1 else '.','search_limits.txt'),'w').write('\n'.join(o)); print('written')
