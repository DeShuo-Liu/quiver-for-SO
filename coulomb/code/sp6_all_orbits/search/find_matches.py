"""All candidates that agree with a closure to all orders, for every group of the allowed lattice copies.  The lines of matches.txt:  orbit | nodes | edges | summed copies | number of allowed copies | file
usage: python3 find_matches.py ORBIT files     ORBIT for example 2.2.1.1.1.1.1.1.1.1"""
import sys,os,re
import common
import post3 as p3
from hits import parse,sheets,nd,ev,orbs,P
from hit12 import run,hits,target
from post import SG
name='sp6_'+sys.argv[1]
def exact(L):
    """quivers with ordinary and double edges"""
    T=orbs(name)
    for K in (6,8): L=[l for a in range(0,len(L),200) for l,H in zip(L[a:a+200],run(L[a:a+200],K)) if any(w==name for w,g in hits(l,H,K))]
    for l in L:
        w,N,E=parse(l); S=sheets(N,E); r=ev([([nd(x) for x in N],E,S,2)])[0]
        for G in SG(len(S).bit_length()-1):
            if not any(isinstance(r[x],str) for x in G) and tuple(sum(r[x][i] for x in G)%P for i in (0,1))==T: yield l,[S[x] for x in G],len(S)
def exact3(L):
    """quivers with triple or quadruple edges"""
    T=list(target(name,8))
    for l in L:
        w,N,E=p3.parse(l); S=p3.sectors3(N,E); r=p3.ser([p3.g(N,E)+(S,2)],4,2)[0]
        for G in SG(len(S).bit_length()-1):
            if any(isinstance(r[x],str) for x in G) or [sum(r[x][k] for x in G) for k in range(9)]!=T: continue
            c=[S[x] for x in G]; v=p3.ev([p3.g(N,E)+(c,2)])[0]
            if not any(isinstance(x,str) for x in v) and tuple(sum(x[i] for x in v)%P for i in (0,1))==orbs(name): yield l,c,len(S)
if __name__=='__main__':
    seen={}
    for f in sys.argv[2:]:
        for l in open(f):
            l=l.strip(); k=tuple(x.strip() for x in l.split('|')[1:3])
            if l and k not in seen: seen[k]=(l,os.path.basename(f))
    src=dict(seen.values()); t3=[l for l in src if '>>' in l or '<<' in l]
    for g,L in ((exact,[l for l in src if l not in set(t3)]),(exact3,t3)):
        for l,c,n in g(L) if L else (): a=[x.strip() for x in l.split('|')]; print(name,'|',a[1],'|',a[2],'|',' '.join(''.join(map(str,s)) for s in c),'|',n,'|',src[l],flush=True)
