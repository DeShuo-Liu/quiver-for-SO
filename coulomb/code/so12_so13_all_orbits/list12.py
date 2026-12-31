"""Builds quivers.json: for every orbit the chain (chains12.py), the other quivers that the search found (classes.json, search/loops.txt), the quivers of the rule of
../so5_to_so11_all_orbits/words.py with more double edges than the search allowed, and the quiver with an even flux sum (even12.py), each with its literature."""
import sys
import paths12
from orbits12 import orbits
from chains12 import chain
from chains import parse
from final12 import load as classes
from final import rate,text,ncop,best
from cls import normal,key
from cls2 import Classes2
from words import allsp,words
from jm import dimorb,special
from even12 import balanced
from quivers import nodes,edges,copies
from quivers12 import save
# closures that are not normal: the rule of Kraft and Procesi (../../nonnormal_closures_all.pdf)
NOTNORMAL={(12,(5,3,2,2)),(13,(9,2,2)),(13,(5,4,4)),(13,(4,4,2,2,1)),(13,(5,2,2,2,2)),(13,(3,3,3,2,2))}
tr=lambda N,E:(nodes(N),edges(E))
# literature, by quiver: (n, partition) -> list of (nodes, edges, half-odd copies, references); the chains of the special orbits are of type T_rho ('rule')
CHAIN={(12,(11,1)):'1',(13,(13,)):'1',(13,(5,3,3,1,1)):'5,10',(12,(2,)*6):'7',(12,(2,2,2,2,1,1,1,1)):'7',(12,(2,2)+(1,)*8):'7'}
LIT={(12,(2,2)+(1,)*8):[('u1 u2[1] u2 u2 u1 u1','0-1 1-2 2-3 3-4 3-5','000000','4,6'),('d1 d1 c1 d2 c1 d1 c1 d1','0-2 1-2 2-3 3-4 4-5 3-6 6-7','00000000 11111111','13')],
     (12,(3,)+(1,)*9):[('u2[2] u2 u2 u2 u1 u1','0-1 1-2 2-3 3-4 3-5','000000','6')],
     (12,(2,2,2,2,1,1,1,1)):[('u4[1] u2 u2 u3 u2 u1','0-1 0-2 0-3 3-4 4-5','000000','6,9'),('d3 c1 c1 d1 c1 d1 c2 d2 c1 d1','0-1 0-2 2-3 0-4 4-5 0-6 6-7 7-8 8-9','0000000000 1111111111','13')],
     (12,(2,)*6):[('u4 u2 u3 u2 u1 u3[2]','0-1 0-2 2-3 3-4 0-5','000000','6')],
     (13,(2,2)+(1,)*9):[('u1 u2[1] u2 u2 u2 u1','0-1 1-2 2-3 3-4 4>5','000000','4,6,12')],
     (13,(3,)+(1,)*10):[('a2 u2 u2 u2 u2[1] u1','0-1 1-2 2-3 3-4 4-5','000000','8,12'),('u2[2] u2 u2 u2 u2 u1','0-1 1-2 2-3 3-4 4>5','000000','4,6')],
     (13,(2,2,2,2,1,1,1,1,1)):[('u1 u2 u3 u4[1] u4 u2','0-1 1-2 2-3 3-4 4>5','000000','6,12')],
     (13,(2,)*6+(1,)):[('u1 u2 u3 u4 u5 u3[1]','0-1 1-2 2-3 3-4 4>5','000000','6,12')]}
def boxed(N,sh): return 'box' if any(s[i] and N[i][2] for s in sh for i in range(len(N))) else None
if __name__=='__main__':
    CL={}
    for t,N,E,sh,box,al in classes(): CL.setdefault(t,[]).append((N,E,sh,box))
    LOOP={}
    try:
        for l in open(paths12.HERE+'/search/loops.txt'):
            w=[x.strip() for x in l.split('|')]; LOOP.setdefault(w[0],[]).append((nodes(w[1]),edges(w[2]),copies(w[3]),'box' if len(w)>4 else None))
    except FileNotFoundError: pass
    R=[]
    for n in (12,13):
        for l in orbits(n):
            t='so%d_%s'%(n,'.'.join(map(str,l))); C=Classes2(); Q=[]
            f=lambda N,E,sh:C.find((t,key(*normal(allsp(N,E),E,sh))))
            def put(N,E,sh,box,lit='',kind='',ortho=(),even=None): Q.append(dict(N=N,E=E,sh=sh,box=box,allowed=ncop(N,E,sh,box),lit=lit,kind=kind,ortho=tuple(ortho),even=even))
            N,E,sh,O=parse(chain(l)); sp=special('so',l); put(N,E,sh,None,CHAIN.get((n,l),'rule' if sp else ''),'refl' if O else '',O)
            tree=[]                                                          # classes of the search, then words that were not found
            for q in CL.get(t,[]): tree.append(q)
            W=words(n,0) if l==(2,2)+(1,)*(n-4) else words(n,1) if l==(3,)+(1,)*(n-3) else []; W=[(N1,E1,sh1,boxed(N1,sh1)) for _,N1,E1,sh1 in W]
            LT=[(nodes(a),edges(b),copies(c),None,r) for a,b,c,r in LIT.get((n,l),[])]
            for x in [(N,E,sh,None)]*(not O)+tree+W+[x[:4] for x in LT]: C.add(t,allsp(x[0],x[1]),x[1],x[2],x[3])
            seen={f(N,E,sh)} if not O else set(); lit={f(*x[:3]):x for x in LT}; rest={}
            assert not (seen&set(lit)),t
            for q in tree:
                k=f(*q[:3])
                if k not in seen: seen.add(k); rest[k]=q
            miss={}
            for q in W:
                k=f(*q[:3])
                if k not in seen: miss.setdefault(k,[]).append(q)
            for k,v in miss.items(): rest[k]=best(v)
            assert set(lit)<=set(rest),(t,'literature without a match')
            for k,q in sorted(rest.items(),key=lambda x:(x[0] not in lit,rate(*x[1]),text(*x[1][:3]))): put(*lit.get(k,q+('',)))      # known quivers in the form of the paper
            for N1,E1,sh1,box in LOOP.get(t,[]): put(N1,E1,sh1,box,'','loop')
            k,j=l.count(2)//2,(l.count(1)-1)//2
            if l==(3,)+(2,)*(2*k)+(1,)*(2*j+1) and k>1: N1,E1=balanced(k,j); put(N1,E1,[(0,)*len(N1)],None,'','even',(),len(N1)-1)
            R.append(dict(n=n,lam=l,D=dimorb('so',l)//2,special=sp,normal=(n,l) not in NOTNORMAL,quivers=Q))
            if len(Q)>1 or miss: print('so(%d) %-26s %3d quivers%s'%(n,','.join(map(str,l)),len(Q),', %d of them from the rule only'%len(miss) if miss else ''))
    save(R); print({n:(sum(r['n']==n for r in R),sum(len(r['quivers']) for r in R if r['n']==n)) for n in (12,13)})
