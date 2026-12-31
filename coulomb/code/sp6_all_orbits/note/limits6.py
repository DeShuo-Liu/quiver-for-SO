"""Writes ../search_limits.txt from searches.json and ../search/cases.txt.  usage: python3 limits6.py"""
import os,sys,json; H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[os.path.join(H,'..')]
from sp6 import *
from dual_data import fl
S=json.load(open(H+'/searches.json')); R=load(); CASE={}
for l in open(H+'/../search/cases.txt'):
    a,b=l.split('#'); w=a.split(); CASE[w[0]]=(int(w[1]),int(w[2]),int(w[3]),{tuple(map(int,x.split('<')[0].split(','))) for x in b.split()})
DONE=set(S['folds_done'])
KIND=dict(treeB='balanced',tree3B='balanced, triple',tree='trees',treeL='trees, less',tree3='trees, triple',tree4='trees, quadruple',loop='one loop',loop3='one loop, triple')
with open(H+'/../search_limits.txt','w') as f:
    p=lambda *a: print(*a,file=f)
    p("""Limits of the searches behind sp6_all_orbits_quivers.pdf
========================================================

nodes          SO(2r), SO(2r+1), Sp(r), U(r), each with a box; also with one or two hypermultiplets in the adjoint, or for Sp(r) in the second antisymmetric representation ("loops on a node")
edges          ordinary, double, triple, quadruple
over-balance   number of half-hypermultiplets (flavours for U(r)) above 4r+2 for Sp(r), 4r for SO(2r+1), 4r-2 for SO(2r), 2r for U(r).  Nodes below balance were not used
filter         agreement with a closure or cover through t^4, then t^6, t^8 and t^10, then to all orders, for every group of allowed lattice copies


1. Quivers without double edges
-------------------------------
Trees and quivers with one closed loop, against the closure and all its covers.  Data: dimension h and flavour algebra of the Higgs branch, from the dual partitions rho of so(13) and of sp(6)
(dual_data.py).  At most six nodes U(r) or SO(2): each of them gives the Coulomb branch a U(1) symmetry, and sp(6) has rank six.  Rank of U(r) at most 6, of the other nodes at most 8.  Every edge multiplicity, but only even ones between two SO or two Sp nodes.  No bound on the
over-balance apart from h.  "tested" is half of the number of quivers built, because every quiver is built about twice.  "two loops": the search also covered quivers with two closed loops.
""")
    p('%-26s %3s   %-7s %3s  %-24s %-14s %s'%('orbit','D','rho of','h','flavour','tested',''))
    for r in sorted(R,key=lambda r:(r['D'],r['lam'])):
        x=S[str(r['lam'])]; a='%-26s %3d'%(short(r['lam']),r['D'])
        if not x['data']: p('%s   no dual partition, not searched'%a)
        for n,k,h,(t,b,big),done,m,two in x['data']: p('%s   %-7s %3d  %-24s %-14s %s'%(a,'so(13)' if k=='so' else 'sp(6)',h,fl(t,b,big),m if done else 'NOT FINISHED','two loops' if two else '')); a=' '*30
    p('\nWith one more node SU(N), 3 <= N <= 8, for the data '+', '.join(S['su'])+' (rank_h_numbers of u(1) and su(2)_larger factor): no closure, and two quivers with SU(3) for the double cover of (2,2,1^8).  These are the finished data with a factor u(1).  Without such a factor a node SU(N) is possible only in a tree of U nodes without boxes.  All those trees, with any ranks and D <= 36, were tested too (search/unitary_trees.cpp): none.')
    p("""

2. Quivers with double, triple and quadruple edges within bounds
----------------------------------------------------------------
Total over-balance at most a and at most b double (triple, quadruple) edges, written a/b; a/0 is the search without double edges, but with single edges between two SO or two Sp nodes, which section 1
does not contain.  An ordinary edge or a double edge counts once or twice (an ordinary one four times if the closure has an A3 singularity).  "less": without loops on nodes and without double edges
that count twice.  "balanced": trees in which every node is balanced, 0/b, with U(r) of rank up to 8 and without any assumption on the singularities of the closure.  The other searches have U(r) of
rank up to 6, and they leave out boxes and edges counted twice that give a two-dimensional singularity which the closure does not have.  SO and Sp nodes can have every rank up to D.
""")
    for r in sorted(R,key=lambda r:(r['D'],r['lam'])):
        x=S[str(r['lam'])]['double']; p('%-26s %3d   %s'%(short(r['lam']),r['D'],';  '.join('%s %s'%(KIND[k],', '.join('%d/%d'%(e,m) for e,m,_ in x[k])) for k in KIND if k in x) or '--'))
    p("""

3. Foldings
-----------
Trees with double edges that are foldings of a larger quiver without double edges.  A case is one set of data of the larger quiver (search/parents.py, search/cases.txt): rank and h, and the flavour
algebra.  No bound on the over-balance.  "open": the cases that are not finished, with their number of cases for each h of the larger quiver.
""")
    for r in sorted(R,key=lambda r:(r['D'],r['lam'])):
        C=[c for c in CASE if r['lam'] in CASE[c][3]]; o={}
        for c in C:
            if c not in DONE: o[CASE[c][2]]=o.get(CASE[c][2],0)+1
        n=S[str(r['lam'])]['folds'][2]; p('%-26s %3d   %3d of %3d cases, %d foldings%s'%(short(r['lam']),r['D'],sum(c in DONE for c in C),len(C),n,('   open: '+' '.join('h=%d:%d'%x for x in sorted(o.items()))) if o else ''))
    p("""

4. One closed loop together with double edges
---------------------------------------------
Quivers of SO and Sp nodes of rank at most 4, against all closures and covers of the rank D (search/loops.sh).  a/b/c/d: over-balance at most a on each node and at most b in total, at most c nodes that are
not balanced, at most d edges that count twice.  At most one box, of 2 or 4, at most three branches on the loop, at most 22 nodes.  For D = 6 and 11 there is also the search "one loop" of section 2.
""")
    for k,v in sorted(S['loops'].items()): p('%-45s D = %s'%(k,', '.join(map(str,v))))
    p("""They find the rings for (3,3,1^6) and for the double covers of (4,2,1^6) and (2^4,1^4) again, which have no double edge, and nothing else.""")
    p("""

5. Trees of U(r) nodes
----------------------
All trees of U(r) nodes with one box (six nodes) or without a box (seven nodes, the overall U(1) removed at a long node), with ordinary edges and double edges, or ordinary edges and triple edges,
without edges that count twice and without adjoint hypermultiplets (search/unitary).  Total rank at most 36, no bound on the single ranks or the over-balance.  Lattice: integer fluxes, and for double edges with a box every group of at most 8 copies with
half-odd fluxes on long parts that allow them; there the box is at most 4 above its least value.  The same for sp(3), sp(4) and sp(5), whose closures have D up to 9, 16 and 25.  Every match is the quiver no. 1
of a closure (2^k,1^(2n-2k)) or of its double cover, in another form.  The numbers of quivers below are numbers of cases: branches with the same contribution are evaluated together, and a quiver
without a box is evaluated once for each of its long nodes.
""")
    for l in open(H+'/../search/unitary/unitary.txt'): p(l.rstrip())
print('search_limits.txt written')
