"""Candidates of tree.cpp and loop.cpp tested without a flux cutoff.  For every tree all subgroups of its half-odd copies are tried; an ordinary component can be half-odd if none of its
nodes is at the short end of a double edge and no box in it is odd (an even box then stands for flavours at the end of a double edge: marked 'box')."""
import sys,re,os; sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import paths
from ao import run,orb,P
from so8_all import show
from itertools import product
def parse(l):
    who,n,e=[x.strip() for x in l.rstrip('\n').split('|')]
    N=[(m[1],int(m[2]),int(m[3] or 0)) for m in (re.match(r'([dbcua])(\d+)(?:\[(\d+)\])?$',w) for w in n.split())]
    E=[(int(m[1]),int(m[3]),m[2]) for m in (re.match(r'(\d+)(-|>>|<<|>|<|=)(\d+)$',w) for w in e.split())]
    return who.split(','),N,E
def comps(n,E):
    c=list(range(n))
    def f(x):
        while c[x]!=x: x=c[x]
        return x
    for i,j,s in E:
        if s in '-=': c[f(j)]=f(i)
    return [f(i) for i in range(n)]
def subgroups(k):
    if k==0: return [(0,)]
    S={(0,)}; ch=True
    while ch:
        ch=False
        for g in list(S):
            for x in range(1,2**k):
                if x not in g:
                    h=set(g)
                    for y in g: h.add(x^y)
                    h=tuple(sorted(h))
                    if h not in S: S.add(h); ch=True
    return sorted(S,key=lambda g:(len(g),g))
SG=[subgroups(k) for k in range(5)]
def sectors(N,E):
    c=comps(len(N),E); short=set()
    for i,j,s in E:
        if s in ('>','>>'): short.add(c[j])
        if s in ('<','<<'): short.add(c[i])
    odd={c[i] for i,x in enumerate(N) if x[2]%2}; free=[r for r in sorted(set(c)) if r not in short and r not in odd]
    sh=[tuple(1 if c[i] in free and m>>free.index(c[i])&1 else 0 for i in range(len(N))) for m in range(2**len(free))]
    return len(free),sh
def test(lines,chunk=4000):
    """yields (target, N, E, shifts used)"""
    n=0
    for a in range(0,len(lines),chunk):
        J=[]
        for l in lines[a:a+chunk]:
            who,N,E=parse(l); k,sh=sectors(N,E); J.append((who,N,E,k,sh))
        R=run([(N,E,sh,(0,)) for who,N,E,k,sh in J])
        for (who,N,E,k,sh),r in zip(J,R):
            n+=1
            if r[0] is None: continue
            for w in who:
                t=orb(tuple(int(x) for x in w.split('_')[1].split('.')))
                for g in SG[k]:
                    if any(r[x] is None for x in g): continue
                    if tuple(sum(r[x][0][i] for x in g)%P for i in (0,1))==t: yield w,N,E,[sh[x] for x in g],len(sh)
if __name__=='__main__':
    import time
    for f in sys.argv[1:]:
        L=open(f).read().splitlines(); t=time.time(); K=0
        for w,N,E,sh,tot in test(L):
            K+=1; half=[' '.join(map(str,s)) for s in sh if any(s)]; box=any(s[i] and N[i][2] for s in sh for i in range(len(N)))
            print('%-24s %-90s %s%s%s'%(w,show(N,E),'integer' if not half else 'copies '+' | '.join(half),'' if len(sh)==tot else ' (of %d)'%tot,' box' if box else ''),flush=True)
        print('# %s: %d candidates, %d equal to all orders, %.1fs'%(f,len(L),K,time.time()-t),flush=True)
