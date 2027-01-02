"""The quivers of the examples in the note, compared directly: their Hilbert series at a random point t of the field (exact in t, no cutoff).          python3 check_examples.py"""
import time
from multiprocessing import Pool
import levelsum
from levelsum import *
def quiver(nodes,edges,primed=()):
    """nodes 'd1 c2[1] u3 ...', edges 'i-j', 'i=j' (times 2), 'i>j' (double edge, j short); primed: nodes whose fluxes can also be all half-odd"""
    N=[]
    for w in nodes.split(): f=int(w[w.index('[')+1:-1]) if '[' in w else 0; w=w.split('[')[0]; N.append((w[0],int(w[1:]),f,0))
    E=[]
    for w in edges.split():
        for s in '-=><':
            if s in w: i,j=w.split(s); E.append((int(i),int(j),s))
    n=len(N); return N,E,[[0]*n]+([[H if i in primed else 0 for i in range(n)]] if primed else [])
Q={
 '(3^2) of so(6)':{'no. 1':quiver('d1 c1 d2[2] c1[2]','0-1 1-2 2-3'),'no. 2':quiver('u2[1] u1 u2[2]','0-1 0-2')},
 '(2^4,1^4) of so(12)':{'no. 1':quiver('d1 c1 d2 c2[1] b2 c2[1] d2 c1 d1','0-1 1-2 2-3 3-4 4-5 5-6 6-7 7-8'),'no. 2':quiver('u4[1] u2 u2 u3 u2 u1','0-1 0-2 0-3 3-4 4-5'),
    'no. 3':quiver('d3 c1 c1 d1 c1 d1 c2 d2 c1 d1','0-1 0-2 2-3 0-4 4-5 0-6 6-7 7-8 8-9',range(10)),'no. 4':quiver('c2 u3 u2 u1 u3 u2 u1','0-1 1-2 2-3 0-4 4-5 5-6',range(7))},
 '(2^6) of so(12)':{'no. 1':quiver('d1 c1 d2 c2 d3[2] c2 d2 c1 d1','0-1 1-2 2-3 3-4 4-5 5-6 6-7 7-8'),'no. 2':quiver('u4 u2 u3 u2 u1 u3[2]','0-1 0-2 2-3 3-4 0-5'),
    'SO(6) with three legs (new)':quiver('d3 c2 d2 c1 d1 c1 d1 c2 c1 d1','0-1 1-2 2-3 3-4 0-5 5-6 0-7 7=8 8-9',range(10))},
}
def job(a):
    k,n,seed=a; rnd=random.Random(seed); levelsum.ROOT[0]=rnd.randrange(2,P); t=pow(levelsum.ROOT[0],12,P); t0=time.time(); N,E,C=Q[k][n]; return k,n,total(N,E,C,lambda z,s:(),t,[]),time.time()-t0
if __name__=='__main__':
    with Pool() as p: R=p.map(job,[(k,n,11) for k in Q for n in Q[k]],1)
    for k in Q: L=[r for r in R if r[0]==k]; print('%-22s %s:  %s'%(k,', '.join(r[1] for r in L),'all equal' if len({r[2] for r in L})==1 else 'DIFFERENT '+str([r[2] for r in L])),[round(r[3],1) for r in L])
