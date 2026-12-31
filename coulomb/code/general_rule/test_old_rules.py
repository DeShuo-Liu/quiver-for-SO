"""python3 test_old_rules.py Nmax nmax     quiver.py against the two rules on file: so(N) ../nonspecial_orbits/rule.py, sp(n) ../sp2_to_sp7_chains/rule.py  (nodes, boxes, reflections, sum of ranks = D)"""
import sys,os,importlib.util
import quiver as Q
CODE=os.environ.get('CODE',os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
def load(name,path):
    d=os.path.dirname(path); sys.path.insert(0,d); s=importlib.util.spec_from_file_location(name,path); m=importlib.util.module_from_spec(s); s.loader.exec_module(m); sys.path.remove(d); return m
so=load('sorule',os.path.join(CODE,'nonspecial_orbits','rule.py')); sp=load('sprule',os.path.join(CODE,'sp2_to_sp7_chains','rule.py'))
key=lambda groups:sorted(tuple(sorted(g)) for g in groups)
def cmp_so(p):
    N=sum(p); ns,nodes,flips=so.predicted(p); node,G=Q.so_chain(p); a={N-n:['Sp' if t=='c' else 'SO',r if t=='c' else 2*r,f] for n,(t,r,f) in zip(ns,nodes)}
    return a==node and key([N-ns[j] for j in g] for g in flips)==key(G) and sum(v[1]//(1 if v[0]=='Sp' else 2) for v in node.values())*2==Q.dimorb('so',p)
def cmp_sp(l):
    n=sum(l)//2; nodes,refl=sp.chain(l); node,G=Q.sp_chain(l); fixed={2*(n-j) for g,t in refl if t=='fixed' for j in g}; a={2*n-1-k:['SO-' if 2*n-1-k in fixed else t,x,f] for k,(t,x,f) in enumerate(nodes)}
    return a==node and key([2*(n-j) for j in g] for g,t in refl if t=='gauged')==key(G) and sum(v[1]//2-(v[0]=='SO-') if v[0]!='Sp' else v[1] for v in node.values())*2==Q.dimorb('sp',l)
a,b=int(sys.argv[1]),int(sys.argv[2])
L=[p for N in range(3,a+1) for p in Q.orbits('so',N)]; print('so(3) to so(%d): %d nonzero orbits, %d differences'%(a,len(L),sum(not cmp_so(p) for p in L)),flush=True)
L=[p for n in range(2,b+1) for p in Q.orbits('sp',2*n)]; print('sp(2) to sp(%d): %d nonzero orbits, %d differences'%(b,len(L),sum(not cmp_sp(p) for p in L)))
