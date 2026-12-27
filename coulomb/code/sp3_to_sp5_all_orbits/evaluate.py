"""Python side of evaluate.cpp: the monopole formula of any quiver, summed without a cutoff on the fluxes, at two points t of the field with 2^61-1 elements.
values(N,E,sh)   sum over the lattice copies sh, as a pair of values;  N, E, sh as in quivers.py
orbit(name)      the same two values for the Hilbert series of an orbit closure, name = 'sp4_4.2.2';  cover(name) for a double cover (double_covers.json)
Compile first:  g++ -O3 -march=native -fopenmp -o evaluate evaluate.cpp"""
import subprocess,os,json
H=os.path.dirname(os.path.abspath(__file__)); P=(1<<61)-1; inv=lambda y:pow(y,P-2,P)
V1,V2,MM=[int(x) for x in subprocess.run([H+'/evaluate','points'],capture_output=True,text=True).stdout.split()]
SER=json.load(open(H+'/numerators.json')); COV=json.load(open(H+'/double_covers.json'))
EDGE={'-':(1,1,1),'=':(1,1,2),'>':(2,1,1),'<':(1,2,1),'R':(2,1,2),'L':(1,2,2),'>>':(3,1,1),'<<':(1,3,1)}      # long factor of i, long factor of j, multiplicity
def orbit(name):
    D,n=SER[name]; r=[]
    for v in (V1,V2): x=pow(v,MM,P); r.append(sum(y*pow(x,i,P) for i,y in enumerate(n))%P*inv(pow(1-x,2*D,P))%P)
    return tuple(r)
def cover(name): return tuple(COV[name]['points'])
def node(x,k=1): T,r,f=x; return '%s %d %d %d %d'%('c' if T=='e' else T,r,f,11 if T=='e' else 0,k)              # 11: one hypermultiplet in the second antisymmetric representation
def run(mode,N,E,sh,k,ek,Q):
    k=k or [1]*len(N); ek=ek or [1]*len(E); ed=['%d %d %d %d %d'%((i,j)+EDGE[s][:2]+(EDGE[s][2]*m,)) for (i,j,s),m in zip(E,ek)]
    l='0|%s|%s|%d|%s'%(','.join(node(x,y) for x,y in zip(N,k)),','.join(ed),Q,';'.join(' '.join(map(str,s)) for s in sh))
    p=subprocess.run([H+'/evaluate']+mode,input=l+'\n',capture_output=True,text=True); assert p.returncode==0,p.stderr
    return [[int(y) for y in w.split(',')] if ',' in w else w for w in p.stdout.split(' :')[1].split()]
def copies(N,E,sh,k=None,ek=None,Q=2):
    """values of the single lattice copies; the fluxes of node i are in s[i]/Q + Z.  k[i]: node i stands for k identical nodes that are exchanged, ek[e]: the same for edge e"""
    o=run(['eval'],N,E,sh,k,ek,Q); assert all(not isinstance(w,str) for w in o),(N,E,o); return [tuple(w) for w in o]
def series(N,E,sh,K,Q=2,U=1):
    """coefficients of x^0, x^(1/U), ..., x^K, x = t^2, for the single copies"""
    return run(['ser',str(K),str(U)],N,E,sh,None,None,Q)
def add(L): return tuple(sum(x[i] for x in L)%P for i in (0,1))
def values(N,E,sh,**a): return add(copies(N,E,sh,**a))
