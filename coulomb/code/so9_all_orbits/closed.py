"""Closed forms.  The function ring of an orbit of dimension 2D has Hilbert series N(x)/(1-x)^(2D), x=t^2, with N palindromic of degree D.
Compute N from the exact series, then test the monopole formula of every quiver through x^K with K > D."""
import sys
from math import comb
from multiprocessing import Pool
from so9_all import *
def num(h,D):
    K=len(h)-1; return [sum((-1)**i*comb(2*D,i)*h[k-i] for i in range(min(k,2*D)+1)) for k in range(K+1)]
def job(a):
    i,K=a; lam,q,e,opt=TABLE[i]; D=dimorb('so',lam)//2; e=e or o(q); t=time.time()
    h=hilbert(q,e,K,**opt); return i,lam,D,show(q,e),num(h,D),time.time()-t
if __name__=='__main__':
    K=int(sys.argv[1]); N={}
    for lam in {x[0] for x in TABLE}:
        D=dimorb('so',lam)//2; n=num(list(hseries('so',lam,D+3)),D); assert n[D+1:]==[0,0,0] and n[:D+1]==n[:D+1][::-1],(lam,n); N[lam]=n[:D+1]
    for lam in sorted(N,key=lambda l:-dimorb('so',l)): print(lam,'D=%d'%(dimorb('so',lam)//2),'N =',N[lam])
    with Pool(4) as p:
        for i,lam,D,s,n,t in p.imap(job,[(i,K) for i in range(len(TABLE))]):
            ok=n[:D+1]==N[lam] and not any(n[D+1:]); print(lam,s,'numerator equal and zero up to x^%d'%K if ok else ('DIFFERS',n),'%.0fs'%t,flush=True)
