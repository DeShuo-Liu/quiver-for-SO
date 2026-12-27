"""double covers of nilpotent orbits of sp(n) on which the centre of Sp(n) acts non-trivially: the odd part of the ring of functions (odd powers of t).  Same method as cov.py."""
import sys,json
from cov import *
def odd_characters(lam):
    h=hwt(lam); n=len(h); ev=sorted({a for a in lam if a%2==0}); out=[]
    dims={j:sum(1 for a in lam if a%2==0 and a>=2*j+2) for j in range(max(lam)//2+1)}; js=[a//2-1 for a in ev]
    rep=[min(j for j in dims if dims[j]==dims[k]) for k in js]
    for r in range(1,len(rep)+1):
        for J in itertools.combinations(sorted(rep),r):
            if sum(dims[j] for j in J)%2==0: continue
            deg=sum(dims[j]*(2*j+1) for j in J); mu=[0]*n
            for j in J:
                k=[i for i in range(n) if h[i]==2*j+1]; assert len(k)==dims[j]
                for i in k: mu[i]+=1
            out.append((J,tuple(mu),deg))                              # deg is now the power of t
    return out
def job(a):
    lam,J,mu,d=a; v,s=H(lam,mu,0,K=5); return lam,J,mu,d,v,s
if __name__=='__main__':
    from multiprocessing import Pool
    from chain import parts,okC,dimC
    out={}
    for n in map(int,sys.argv[1:]):
        L=sorted([p for p in parts(2*n) if okC(p) and p[0]>1],key=dimC); JJ=[(lam,)+c for lam in L for c in odd_characters(lam)]
        with Pool(3) as p:
            for lam,j,mu,d,v,s in p.imap(job,JJ,chunksize=1):
                nm='sp%d_'%n+'.'.join(map(str,lam)); o=orbs(nm); so=series(nm,5); assert MM%2==0
                odd=[x*pow(pow(w,MM//2,P),d,P)%P for x,w in zip(v,(V1,V2))]; key=nm+'~c'+''.join(map(str,j))
                ser=[0]*11
                for k in range(6): ser[2*k]+=so[k]
                for k,x in enumerate(s):
                    if d+2*k<11: ser[d+2*k]+=x
                out[key]=dict(D=NS[nm][0],points=[(a+b)%P for a,b in zip(odd,o)],tseries=ser,mu=mu,deg=d); print(key,'D=%d'%NS[nm][0],'t-degree of the first odd part %d'%d,s,flush=True)
        json.dump(out,open('covodd%d.json'%n,'w')); out={}
