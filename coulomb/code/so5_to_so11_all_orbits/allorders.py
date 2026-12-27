"""Exact comparison of a monopole formula with an orbit, as rational functions in t.

The level-set recursion of so8_all.py turns the monopole formula into a finite triangular system whose coefficients are rational functions of t.  Here it is
solved at a random point v of the field with p = 2^61-1 elements (t^2 = x = v^24) instead of as a power series.  The orbit has H = N(x)/(1-x)^(2D) with N palindromic
of degree D (the normalisation of a nilpotent orbit closure is Gorenstein), so N follows from the series up to x^(D//2).  Two different rational functions of
degree < 10^6 agree at a random point with probability < 10^-12, and two points are used."""
import random,itertools,json,os
import paths
from functools import reduce
from math import gcd,comb
from so8_all import setup,energy,states,d,c,b,u,a,chain,tree,show,nm
from jm import dimorb,partitions,ok,special
P=(1<<61)-1
inv=lambda y:pow(y,P-2,P)
def evalmod(nodes,edges,shift,v,refl=((),)):
    """one lattice copy at t^2 = v^24; list of values, one for each set of reflected SO(2r) nodes in refl"""
    s,step=setup(nodes,edges,shift); S=states(nodes); tri=any('>>' in e[2] or '<<' in e[2] for e in edges); unit=1 if tri else 3       # energy: 24 Delta or 8 Delta
    per=reduce(lambda a,b_:a*b_//gcd(a,b_),[q for q,_ in step]); g=reduce(gcd,[q for q,_ in step]+[z for _,z in step]); step=[(q//g,z//g) for q,z in step]; per//=g
    n=len(nodes); hop=[[(l-z)%q==0 for q,z in step] for l in range(per)]; x=pow(v,24,P); R_=max(r for _,r,_ in nodes)
    fac=[1]; evn=[1]
    for q in range(1,R_+1): fac.append(fac[-1]*inv(1-pow(x,q,P))%P); evn.append(evn[-1]*inv(1-pow(x,2*q,P))%P)
    def zero(T,z,neg):
        if T in 'ua': return fac[z]
        if T in 'bc': return evn[z]
        if z==0: return 0 if neg else 2
        return evn[z-1]*inv(1+pow(x,z,P) if neg else 1-pow(x,z,P))%P
    low=[]                                                                  # for each node: state -> list of (factor, lower state)
    W=[{} for _ in range(per)]; Tn=[[{} for _ in range(n+1)] for _ in range(per)]
    isint=[isinstance(q,int) for q in S[0]]
    for k in S:
        e=energy(nodes,edges,s,k)*g*unit; Rr=[]
        for l in range(per):
            part=[]; tot=0; hl=hop[l]; Tl=Tn[l]
            for i in range(n):
                if hl[i]:
                    q=k[i]; Ti=Tl[i]
                    if isint[i]:
                        for j in range(1,q+1): tot+=fac[j]*Ti[k[:i]+(q-j,)+k[i+1:]]
                    else:
                        q0,q1=q
                        for y in range(q0+1):
                            for z in range(q1+1):
                                if y or z: tot+=fac[y]*fac[z]%P*Ti[k[:i]+((q0-y,q1-z),)+k[i+1:]]
                part.append(tot)
            Rr.append((tot,part))
        if e==0:
            assert k==S[0],'not a good quiver'
            for l in range(per): W[l][k]=1
        else:
            assert e>0,'bad quiver'
            pw=[pow(v,e*(j+1),P) for j in range(per)]; ge=inv(1-pw[-1])
            for l in range(per): W[l][k]=sum(Rr[(l+j)%per][0]*pw[j] for j in range(per))%P*ge%P
        for l in range(per):
            w=W[(l+1)%per][k]; Tn[l][0][k]=w
            for i in range(n): Tn[l][i+1][k]=(w+Rr[l][1][i])%P
    out=[0]*len(refl); W1=W[1%per]
    for k in S:
        f=W1[k]; z=[r-(q if isinstance(q,int) else sum(q)) for (T,r,_),q in zip(nodes,k)]
        if any(z_ and o%q for z_,(q,o) in zip(z,step)): continue
        for m,mi in enumerate(refl):
            y=f
            for i,(T,r,_) in enumerate(nodes):
                y=y*zero(T,z[i],i in mi)%P
                if not y: break
            out[m]+=y
    return [y%P for y in out]
CACHE=os.path.join(os.path.dirname(os.path.abspath(__file__)),'numerators.json')              # numerators of the orbit series; delete the file to compute them again
_N={tuple(map(int,k.split('.'))):(D,n) for k,(D,n) in json.load(open(CACHE)).items()} if os.path.exists(CACHE) else {}
def hser(lam,K):
    """series of the orbit closure (normalisation), t^2 = x, through x^K: Jacobson-Morozov resolution; weights of S^d kept in one array per degree"""
    import numpy as np
    from jm import roots
    N=sum(lam); r=N//2; pos=roots('so',N); h=sorted([a_-1-2*i for a_ in lam for i in range(a_)],reverse=True)[:r]
    allr=pos+[tuple(-y for y in w) for w in pos]; g2=[w for w in allr if sum(y*z for y,z in zip(w,h))>=2]; rho2=[sum(w[i] for w in pos) for i in range(r)]
    D=[{(0,)*r:1}]+[{} for _ in range(K)]
    # generating function by repeated multiplication with 1/(1-x e^w), dictionaries keyed by packed weights
    base=4*K+8; pack=lambda m:sum((y+2*K+4)*base**i for i,y in enumerate(m)); off=pack((0,)*r)
    keys=[np.array([off],dtype=np.int64)]+[np.zeros(0,dtype=np.int64)]*K; vals=[np.array([1],dtype=object)]+[np.zeros(0,dtype=object)]*K
    for w in g2:
        dw=sum(y*base**i for i,y in enumerate(w))
        for q in range(1,K+1):
            k2=np.concatenate([keys[q],keys[q-1]+dw]); v2=np.concatenate([vals[q],vals[q-1]]); uq,ix=np.unique(k2,return_inverse=True)
            out=np.zeros(len(uq),dtype=np.int64); np.add.at(out,ix,v2.astype(np.int64)); keys[q],vals[q]=uq,out
    den=1
    for w in pos: den*=sum(y*z for y,z in zip(w,rho2))
    res=[]
    for q in range(K+1):
        k=keys[q].copy(); mu=[]
        for i in range(r): mu.append((k//base**i)%base-(2*K+4))
        tot=0; dimw=np.ones(len(k),dtype=object)
        for w in pos:
            f=np.zeros(len(k),dtype=np.int64)
            for i in range(r):
                if w[i]: f+=w[i]*(2*mu[i]+rho2[i])
            dimw=dimw*f.astype(object)
        tot=int((dimw*vals[q].astype(object)).sum()); assert tot%den==0; res.append(tot//den)
    return res
def numer(lam):
    """D and the palindromic numerator of degree D"""
    lam=tuple(lam)
    if lam not in _N:
        D=dimorb('so',lam)//2; h=hser(lam,D//2); n=[sum((-1)**i*comb(2*D,i)*h[k-i] for i in range(k+1)) for k in range(D//2+1)]
        full=n+[n[D-k] for k in range(D//2+1,D+1)]; assert len(full)==D+1 and full==full[::-1] and min(full)>0; _N[lam]=(D,[int(y) for y in full])
        json.dump({'.'.join(map(str,k)):v for k,v in _N.items()},open(CACHE,'w'))
    return _N[lam]
def orbmod(lam,v):
    D,n=numer(lam); x=pow(v,24,P); return sum(y*pow(x,i,P) for i,y in enumerate(n))%P*inv(pow(1-x,2*D,P))%P
def series(lam,K):
    D,n=numer(lam); return [sum(n[j]*comb(2*D-1+k-j,k-j) for j in range(min(k,D)+1)) for k in range(K+1)]
def same(lam,nodes,edges,shifts=None,groups=((),),pts=2,seed=1):
    """is the sum over the lattice copies, averaged over the reflections in groups, equal to the series of the orbit?"""
    rnd=random.Random(seed); shifts=shifts or [(0,)*len(nodes)]
    for _ in range(pts):
        v=rnd.randrange(2,P); tot=0
        for sh in shifts: tot+=sum(evalmod(nodes,edges,sh,v,groups))
        if (tot*inv(len(groups))-orbmod(lam,v))%P: return False
    return True
if __name__=='__main__':
    import time
    from so8_all import TABLE,MORE
    for lam,name,q,e,opt in TABLE+MORE:
        t=time.time(); g=((),tuple(opt['common'])) if opt.get('common') else ((),)
        print(lam,name,show(q,e),same(lam,q,e,opt.get('shifts'),g),'%.2fs'%(time.time()-t),flush=True)
