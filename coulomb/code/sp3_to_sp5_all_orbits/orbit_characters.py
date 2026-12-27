"""characters of the functions on the (normalised) orbit closures of sp(n): F[q] = {dominant weight: multiplicity}, through degree Q"""
import sys,os,numpy as np
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','so8_all_orbits'))
from jm import roots,dimorb,partitions,ok,special
from functools import lru_cache
from collections import defaultdict
def irreps(lam,Q):
    n=sum(lam)//2; pos=roots('sp',2*n); h=sorted([a-1-2*i for a in lam for i in range(a)],reverse=True)[:n]
    allr=pos+[tuple(-y for y in w) for w in pos]; g2=[w for w in allr if sum(y*z for y,z in zip(w,h))>=2]
    base=4*Q+8; off=sum((2*Q+4)*base**i for i in range(n))
    keys=[np.array([off],dtype=np.int64)]+[np.zeros(0,dtype=np.int64)]*Q; vals=[np.array([1],dtype=np.int64)]+[np.zeros(0,dtype=np.int64)]*Q
    for w in g2:
        dw=sum(y*base**i for i,y in enumerate(w))
        for q in range(1,Q+1):
            k2=np.concatenate([keys[q],keys[q-1]+dw]); v2=np.concatenate([vals[q],vals[q-1]]); o=np.argsort(k2,kind='stable'); k2=k2[o]; v2=v2[o]
            m=np.concatenate([[True],k2[1:]!=k2[:-1]]); ix=np.flatnonzero(m); keys[q]=k2[ix]; vals[q]=np.add.reduceat(v2,ix)
    rho=np.array([n-i for i in range(n)]); out=[]
    for q in range(Q+1):
        mu=np.stack([(keys[q]//base**i)%base-(2*Q+4) for i in range(n)],1)+rho; ab=np.abs(mu); order=np.argsort(-ab,axis=1,kind='stable'); srt=np.take_along_axis(ab,order,1)
        good=(srt[:,-1]>0)&np.all(srt[:,:-1]>srt[:,1:],axis=1); sg=np.prod(np.where(mu<0,-1,1),axis=1); inv=np.zeros(len(mu),dtype=int)
        for i in range(n):
            for j in range(i+1,n): inv+=order[:,i]>order[:,j]
        sg=sg*np.where(inv%2,-1,1); d=defaultdict(int)
        kk=srt[good]-rho; code=sum(kk[:,i]*(200**i) for i in range(n)); v=(vals[q]*sg)[good]; u,ix=np.unique(code,return_inverse=True); s=np.zeros(len(u),dtype=np.int64); np.add.at(s,ix,v)
        for c,x in zip(u,s):
            if x: d[tuple(int(c//200**i%200) for i in range(n))]=int(x)
        assert min(d.values())>=0; out.append(dict(d))
    return out
def domw(n,N):          # dominant weights with even sum <= N
    r=[]
    def rec(p,mx,left):
        if len(p)==n:
            if sum(p)%2==0: r.append(tuple(p))
            return
        for a in range(min(mx,left),-1,-1): rec(p+[a],a,left-a)
    rec([],N,N); return r
@lru_cache(None)
def mults(n,mu):        # Freudenthal: multiplicities of the dominant weights of the irrep mu of sp(n)
    pos=roots('sp',2*n); rho=[n-i for i in range(n)]; dom=lambda w:tuple(sorted(map(abs,w),reverse=True)); nr=lambda w:sum(a*a for a in w)
    W=[w for w in domw(n,sum(mu)) if all(sum(mu[:i+1])>=sum(w[:i+1]) for i in range(n))]; W.sort(key=lambda w:-sum((n-i)*w[i] for i in range(n))); M={mu:1}; c0=nr([a+b for a,b in zip(mu,rho)])
    for w in W:
        if w==mu: continue
        s=0
        for a in pos:
            v=tuple(x+y for x,y in zip(w,a))
            while True:
                m=M.get(dom(v),0)
                if not m: break
                s+=m*sum(x*y for x,y in zip(v,a)); v=tuple(x+y for x,y in zip(v,a))
        d=c0-nr([a+b for a,b in zip(w,rho)])
        if d: assert 2*s%d==0; x=2*s//d
        else: x=0
        if x: M[w]=x
    return M
@lru_cache(None)
def F(lam,Q):
    n=sum(lam)//2; out=[]
    for d in irreps(lam,Q):
        f=defaultdict(int)
        for mu,c in d.items():
            for w,m in mults(n,mu).items(): f[w]+=c*m
        out.append(dict(f))
    return out
def orbits(n):
    L=[p for p in partitions(2*n) if ok('sp',p) and p[0]>1]; L.sort(key=lambda p:dimorb('sp',p)); return L
