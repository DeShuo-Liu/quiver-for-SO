"""Hilbert series of all nilpotent orbit closures of sp(n) (of the normalisation if the closure is not normal), by the Jacobson-Morozov resolution: H = N(x)/(1-x)^(2D), x = t^2, and N is
palindromic of degree D.  No quiver is used.  usage: python3 orbit_series.py n [part parts]  computes the numerators and compares them with numerators.json (n = 5 takes ten seconds,
and the parts can run at the same time)"""
import sys,json,os
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.append(os.path.join(HERE,'..','so8_all_orbits'))
from jm import partitions,ok,special,dimorb,roots
from math import comb
import numpy as np
def hser(alg,lam,K):
    N=sum(lam); r=N//2; pos=roots(alg,N); h=sorted([a_-1-2*i for a_ in lam for i in range(a_)],reverse=True)[:r]
    allr=pos+[tuple(-y for y in w) for w in pos]; g2=[w for w in allr if sum(y*z for y,z in zip(w,h))>=2]; rho2=[sum(w[i] for w in pos) for i in range(r)]
    base=4*K+8; off=sum((2*K+4)*base**i for i in range(r))
    keys=[np.array([off],dtype=np.int64)]+[np.zeros(0,dtype=np.int64)]*K; vals=[np.array([1],dtype=np.int64)]+[np.zeros(0,dtype=np.int64)]*K
    for w in g2:
        dw=sum(y*base**i for i,y in enumerate(w))
        for q in range(1,K+1):
            a,b=keys[q],keys[q-1]+dw
            # merge two sorted arrays
            k2=np.concatenate([a,b]); v2=np.concatenate([vals[q],vals[q-1]]); o=np.argsort(k2,kind='stable'); k2=k2[o]; v2=v2[o]
            m=np.concatenate([[True],k2[1:]!=k2[:-1]]); ix=np.flatnonzero(m); keys[q]=k2[ix]; vals[q]=np.add.reduceat(v2,ix)
    den=1
    for w in pos: den*=sum(y*z for y,z in zip(w,rho2))
    res=[]
    # exact: use modular arithmetic with several primes near 2^31 and CRT, or python big ints on nonzero entries; here float-free object arithmetic in chunks
    primes=[2147483629,2147483587,2147483579,2147483563,2147483549,2147483543]
    M=1
    for p in primes: M*=p
    for q in range(K+1):
        k=keys[q]; mu=[((k//base**i)%base-(2*K+4)) for i in range(r)]; rs=[]
        for p in primes:
            t=(vals[q]%p).astype(np.uint64)
            for w in pos:
                f=np.zeros(len(k),dtype=np.int64)
                for i in range(r):
                    if w[i]: f+=w[i]*(2*mu[i]+rho2[i])
                t=(t*((f%p).astype(np.uint64)))%np.uint64(p)
            rs.append(int(sum(int(x) for x in np.add.reduceat(t,np.arange(0,len(t),1<<20)))%p))
        x=0
        for p,a in zip(primes,rs):
            m=M//p; x+=a*m*pow(m,-1,p)
        x%=M
        if x>M//2: x-=M
        assert x%den==0,(lam,q); res.append(x//den)
    return res
def numer(alg,lam):
    D=dimorb(alg,lam)//2; h=hser(alg,lam,D//2); n=[sum((-1)**i*comb(2*D,i)*h[k-i] for i in range(k+1)) for k in range(D//2+1)]
    full=n+[n[D-k] for k in range(D//2+1,D+1)]
    assert len(full)==D+1 and full==full[::-1] and min(full)>0,(lam,full)
    return D,full
if __name__=='__main__':
    n=int(sys.argv[1]); part=int(sys.argv[2]) if len(sys.argv)>2 else 0; tot=int(sys.argv[3]) if len(sys.argv)>3 else 1; S=json.load(open(os.path.join(HERE,'numerators.json')))
    L=[p for p in partitions(2*n) if ok('sp',p) and p[0]>1]; L.sort(key=lambda p:dimorb('sp',p))
    for i,p in enumerate(L):
        if i%tot!=part: continue
        D,f=numer('sp',p); a=S['sp%d_%s'%(n,'.'.join(map(str,p)))]
        print(p,'D =',D,'special' if special('sp',p) else 'not special',f[:4],'same as numerators.json' if [D,f]==[a[0],a[1]] else 'DIFFERENT from numerators.json',flush=True)
