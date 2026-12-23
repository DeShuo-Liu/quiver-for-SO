"""2n NS5 branes and one (1,2k) fivebrane on an O3 plane: T[Sp(n)] with Sp(n) gauged at level k.
Moving the (1,2k) brane to the left past NS5 branes gives equivalent quivers; the one used is the one whose ranks on the two sides of the
(1,2k) brane are closest.  Its Coulomb branch is compared with the largest orbit of so(2n+1) whose Jordan blocks are all at most 2k.
usage:  python3 brane.py 5 5      n up to 5, through t^10"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [HERE, os.path.join(HERE, '..', 'nonspecial_orbits')]
import time
from fractions import Fraction as Fr
from csm_quiver import *
from jm import hseries
def charge(typ,r): return Fr(r)+(Fr(1,4) if typ=='c' else -Fr(1,4))
def unch(typ,Q): return Q-(Fr(1,4) if typ=='c' else -Fr(1,4))
def quivers(n,k):
    typ=lambda j:'d' if j%2 else 'c'
    L=[((typ(j)),(j+1)//2 if j%2 else j//2) for j in range(1,2*n)]+[('c',n)]     # intervals 1..2n-1 and the end interval left of the (1,2k) brane
    right=[('d',0)]; out=[]
    while True:
        out.append((list(L),list(right)))
        if len(L)==1: break
        flip={'c':'d','d':'c'}
        a=L[-2]; b=L[-1]; c=right[0]
        Q=charge(*a)+charge(*c)-charge(*b)+k; t=flip[a[0]]; r=unch(t,Q)
        if r<0 or r.denominator!=1: break
        L=L[:-1]; right=[(t,int(r))]+right
    return out
def build(L,R,k):
    q=[]
    for t,r in L[:-1]: q.append(('SO',2*r) if t=='d' else ('Sp',r))
    (t,r),(u,s)=L[-1],R[0]
    q.append(('SpSO',r,2*s,k) if t=='c' else ('SOSp',2*r,s,k))
    for v,x in R[1:]:
        if x==0: break
        q.append(('SO',2*x) if v=='d' else ('Sp',x))
    return q
def pick(n,k):
    best=min(quivers(n,k),key=lambda LR:(abs(charge(*LR[0][-1])-charge(*LR[1][0])),len(LR[1])))
    return build(*best,k)
def largest(N,p):
    """largest partition of N with parts <= p and even parts of even multiplicity"""
    best=None
    def rec(rem,mx,cur):
        nonlocal best
        if rem==0:
            if all(cur.count(e)%2==0 for e in set(cur) if e%2==0):
                if best is None or all(sum(cur[:i])>=sum(best[:i]) for i in range(1,N+1)): best=tuple(cur)
            return
        for x in range(min(mx,rem),0,-1): rec(rem-x,x,cur+[x])
    rec(N,p,[]); return best
def special(l): return all(sum(1 for y in l if y%2 and y<e)%2==0 for e in set(l) if e%2==0)
if __name__=='__main__':
    nmax=int(sys.argv[1]); K0=int(sys.argv[2])
    for n in range(int(sys.argv[3]) if len(sys.argv)>3 else 2,nmax+1):
        for k in range(1,n+1):
            lam=largest(2*n+1,2*k);
            q=pick(n,k); K=K0 if n<=5 else K0-1
            t=time.time()
            try: h=hilbert(q,K); e=list(hseries('so',lam,K)); i=next((i for i in range(K+1) if h[i]!=e[i]),None); msg='ok to t^%d'%(2*K) if i is None else 'differs at t^%d: %s vs %s'%(2*i,h[:4],e[:4])
            except AssertionError as ex: msg='bad: %s'%(ex,)
            print('so(%d) k=%d %-22s %-11s %s   %s (%.0fs)'%(2*n+1,k,','.join(map(str,lam)),'special' if special(lam) else 'NON-SPECIAL',msg,text(q),time.time()-t),flush=True)
