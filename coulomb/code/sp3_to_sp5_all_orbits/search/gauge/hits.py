"""all-orders test of candidate lines 'names | nodes | edges' of ring/tree searches: python3 hits.py file [names prefix]"""
import sys,re,time,os; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','exact'))
from gqpy import *
from itertools import combinations
from multiprocessing.pool import ThreadPool
MULT=dict(Q=4,T=3,V=5,W=6,X=7,Y=8,Z=9,P=10,N=11)   # edges counted three or more times
def parse(line):
    a=[x.strip() for x in line.split('|')]; N=a[-2].split(); E=[]
    for w in a[-1].split():
        m=re.match(r'(\d+)(\D+)(\d+)$',w); i,j=int(m[1]),int(m[3])
        if m[2] in MULT: E.append((i,j,1,1,MULT[m[2]])); continue
        k={'R':'2>','L':'2<'}.get(m[2],m[2]); E.append((i,j,k))
    return a[0],N,E
def sheets(N,E):
    n=len(N); par=list(range(n))
    def f(x):
        while par[x]!=x: x=par[x]
        return x
    for e in E:
        if len(e)==5 or e[2] in '-=': par[f(e[0])]=f(e[1])
    comp={}
    for i in range(n): comp.setdefault(f(i),[]).append(i)
    short=set()
    for e in E:
        if len(e)==5: continue
        i,j,k=e
        if k in('>','2>'): short.add(f(j))
        if k in('<','2<'): short.add(f(i))
    free=[c for r,c in comp.items() if r not in short]
    out=[]
    for m in range(1<<len(free)):
        s=[0]*n
        for b,c in enumerate(free):
            if m>>b&1:
                for i in c: s[i]=1
        out.append(tuple(s))
    return out
def nd(s):
    """nodes with one loop: e Sp(r) with an antisymmetric, a U(r) and h SO(2r) with an adjoint hypermultiplet"""
    m=re.match(r'([eah])(\d+)(?:\[(\d+)\])?$',s)
    if not m: return s
    r,f=int(m[2]),int(m[3] or 0); return {'e':('c',r,f-4,1),'a':('u',r,f,1),'h':('d',r,f,1)}[m[1]]
def test(line):
    who,N,E=parse(line); names=sorted(set(re.sub(r'\{.*?\}','',x) for x in re.split(r',(?=sp)',who)))
    names=[w for w in names if w in NS or w in COV]
    S=sheets(N,E)
    try: r=ev([([nd(x) for x in N],E,S,2)])[0]
    except AssertionError: return line,['evaluator failed'],[]
    ok=[i for i,x in enumerate(r) if not isinstance(x,str)]; hit=[]
    d={orbs(w):w for w in (list(NS)+list(COV)) if w[:2]=='sp'}
    for k in range(1,len(ok)+1):
        for g in combinations(ok,k):
            v=tuple(sum(r[x][i] for x in g)%P for i in (0,1))
            if v in d: hit.append((d[v],g))
    return line,[x if isinstance(x,str) else 'ok' for x in r],hit
if __name__=='__main__':
    L=[l.strip() for f in sys.argv[1:] for l in open(f) if l.strip()]; t=time.time(); n=0
    with ThreadPool(4) as p:
        for l,st,h in p.imap_unordered(test,L):
            if h: n+=1; print('EXACT',h,'|',l,flush=True)
            elif any(x!='ok' for x in st): print('no sum',st,'|',l,flush=True)
    print(len(L),'candidates',n,'exact, %.0fs'%(time.time()-t))
