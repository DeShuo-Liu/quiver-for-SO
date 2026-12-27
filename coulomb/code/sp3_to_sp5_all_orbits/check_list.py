"""The list against all exact matches of the searches (search/matches.txt): every match is one of the listed quivers in another form, and no two listed quivers are the same.
Trees: the canonical forms of same_quiver.py (rewritings of nodes, overall U(1) of the U nodes).  Closed loops and Sp(2) with an antisymmetric: equal graphs.
Two matches for (2,1^8) need one rule more, a linear change of the fluxes of the U(1) nodes; both are checked here on random fluxes."""
import os,sys,re,random
import networkx as nx
from networkx.algorithms.isomorphism import categorical_node_match,categorical_edge_match
HERE=os.path.dirname(os.path.abspath(__file__)); from quivers import load,nodes,edges,copies
from check_charges import as_c
MINE=load(); [sys.modules.pop(k) for k in ('quivers',)]; sys.path.insert(0,os.path.join(HERE,'..','so5_to_so11_all_orbits')); import paths
from same_quiver import Classes2
def graph(N,E,sh):
    G=nx.Graph()
    un={i for i,x in enumerate(N) if x[0]=='u'}; free=lambda i: not any(i in (a,b) and (a if b==i else b) in un for a,b,_ in E)       # U(1) without a U neighbour is the same as SO(2)
    for i,(T,r,f) in enumerate(N): G.add_node(i,t=('d' if (T,r)==('u',1) and free(i) else T,r,f,tuple(sorted(s[i] for s in sh))))
    for i,j,s in E:
        u=('u%d'%k for k in [0]); k=len(G); long={'>':i,'R':i,'<':j,'L':j}.get(s); G.add_node('e%d'%k,t='=' if s in '=RL' else '-')      # an edge becomes a node, so that the long end can be marked
        G.add_edge(i,'e%d'%k,l=long==i); G.add_edge(j,'e%d'%k,l=long==j)
    return G
same=lambda A,B: nx.is_isomorphic(A,B,node_match=categorical_node_match('t',None),edge_match=categorical_edge_match('l',None))
C=Classes2(); L=[]; trees=0
def plain(N,E): return len(E)==len(N)-1 and all(T in 'dcu' for T,_,_ in N)
def put(who,N,E,sh,info):
    if any(s in('>>','<<','<<<','>>>') for _,_,s in E): L.append((who,N,E,sh,info)); return
    if plain(N,E) and all(s in '-=<>' for _,_,s in E): C.add(who,N,E,sh,info)
    else: L.append((who,N,E,sh,info))
def E2(s): return [(int(m[1]),int(m[3]),m[2]) for m in (re.match(r'(\d+)(-|>>>|<<<|>>|<<|>|<|=|R|L)(\d+)$',w) for w in s.split())]
n=0
for l in open(os.path.join(HERE,'search','matches.txt')):
    w=[x.strip() for x in l.split('|')]; put(w[0],nodes(w[1]),E2(w[2]),copies(w[3]),None); n+=1
for r in MINE:
    for k,q in enumerate(r['quivers']):
        if q['kind']!='exchange': N,E=as_c(q['N'],q['E']); put(r['target'],N,E,q['sh'],k+1)
R=C.classes(); extra=[]; got=0; only=[]
for who in R:
    for cl in R[who]:
        mine=[x[3] for x in cl if x[3]]; assert len(mine)<=1,(who,cl); got+=len(mine)
        if mine and len(cl)==1: only.append('%s no. %d'%(who,mine[0]))
        if not mine: extra.append((who,cl[0]))
G=[]
for who,N,E,sh,info in L:
    if any(s in ('<<<','>>>') for _,_,s in E): continue
    g=graph(N,E,sh)
    for c in G:
        if c[0]==who and same(c[1],g): c[2].append((N,E,info)); break
    else: G.append([who,g,[(N,E,info)]])
for who,g,c in G:
    mine=[x[2] for x in c if x[2]]; assert len(mine)<=1; got+=len(mine)
    if mine and len(c)==1: only.append('%s no. %d'%(who,mine[0]))
    if not mine: extra.append((who,c[0]))
assert got==32; print(n,'matches; 32 listed quivers, no two of them the same; not among the matches but found by the search without double edges or by hand:',', '.join(only)); print('matches that are not one of the listed forms:')
for who,c in extra: print('  ',who,' '.join('%s%d%s'%(T,r,'[%d]'%f if f else '') for T,r,f in c[0]),'|',' '.join('%d%s%d'%(i,s,j) for i,j,s in c[1]),'|',c[2] if len(c)>3 else '')
# the two forms for (2,1^8)
Z=lambda: random.randint(-6,6)
for _ in range(2000):
    a,b=random.randint(0,1),random.randint(0,1); x,c,y,p,s=Z()+a/2,Z(),Z()+(a+b)/2,Z()+b/2,Z()+b/2
    A=abs(2*x-c)+abs(2*y-c)+abs(2*p+c)+abs(2*p-c)-4*abs(p)+abs(p+s)+abs(p-s)                                       # U(1) => U(1) {<= U(1)} <= Sp(1) - SO(2)
    s0,p1,u,c3,z=c,p,s,2*x-c+2*s,x-y+s; assert z==int(z) and c3==int(c3)                                          # no. 4: SO(2) <= Sp(1) - U(1) => U(1) <= U(1)
    assert A==abs(2*p1+s0)+abs(2*p1-s0)-4*abs(p1)+abs(p1+u)+abs(p1-u)+abs(2*u-c3)+abs(c3-2*z)
    m=Z()+b/2; x,c1,c2,y=Z()+a/2,Z(),Z(),Z()+(a+b)/2
    B=abs(2*x-c1)+abs(c1-2*m)+2*abs(m)+abs(2*m-c2)+abs(c2-2*y); v=(2*x-c1,c1-2*m,2*m,2*m-c2,c2-2*y); assert sum(v)%2==0      # U(1) => U(1) <= U(1)[2] => U(1) <= U(1)
    n4=v[4]; n3=n4+v[3]; n2=n3+v[2]; n1=n2+v[1]; n0=(n1+v[0])/2; assert n0==int(n0) and B==abs(2*n0-n1)+abs(n1-n2)+abs(n2-n3)+abs(n3-n4)+abs(n4)  # no. 1: U(1) => U(1) - U(1) - U(1) - U(1)[1]
print('the two forms for (2,1^8) are no. 4 and no. 1 after a linear change of the U(1) fluxes: checked on 2000 random fluxes')
