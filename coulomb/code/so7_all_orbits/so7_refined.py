"""Third check: the Hilbert series with the topological charges of all U(r) and SO(2) nodes, against the character of the orbit closure.
1. t^2: the charges of the 21 (28) operators must be the roots of so(7) (so(8)) restricted to a subtorus.  This fixes the map from weights to charges.
2. t^4 ... t^(2K): both sides are evaluated at a random point of that subtorus, modulo the prime 2^61-1.
Equal Hilbert series can hide a different symmetry algebra; this check cannot be passed by a quiver whose currents do not form so(7) roots.
Monopole side: whole lattice and whole Weyl group summed directly, a method different from so7_all.py.  Orbit side: Jacobson-Morozov resolution with characters."""
import itertools,sys,time,random,numpy as np
from collections import Counter
from functools import lru_cache
from multiprocessing import Pool
from signed_perm import signed_perms,det_poly,inv_series
from jm import roots,dimorb
P=(1<<61)-1; inv=lambda x:pow(x,P-2,P)
# ---------- orbit side
@lru_cache(None)
def orbit_weights(lam,K):
    """list over d of {weight (doubled coordinates): multiplicity} of the functions of degree d on the normalised closure"""
    N=sum(lam); r=N//2; pos=roots('so',N); h=sorted([a-1-2*i for a in lam for i in range(a)],reverse=True)[:r]
    allr=pos+[tuple(-x for x in v) for v in pos]; g2=[v for v in allr if sum(x*y for x,y in zip(v,h))>=2]; rho2=tuple(sum(v[i] for v in pos) for i in range(r))
    D=[{(0,)*r:1}]+[{} for _ in range(K)]
    for v in g2:
        for d in range(1,K+1):
            for m,c in list(D[d-1].items()): q=tuple(a+b for a,b in zip(m,v)); D[d][q]=D[d].get(q,0)+c
    W=[(p,s,(-1)**sum(p[i]>p[j] for i in range(r) for j in range(i+1,r))*(1 if N%2==0 else (-1)**sum(x<0 for x in s))) for p,s in signed_perms(r) if N%2 or sum(x<0 for x in s)%2==0]
    out=[]
    for d in range(K+1):
        num=Counter()
        for m,c in D[d].items():
            x=[2*a+b for a,b in zip(m,rho2)]
            for p,s,e in W: num[tuple(s[i]*x[p[i]] for i in range(r))]+=e*c
        for v in pos:                                                          # divide by z^v - 1 in the doubled lattice: exact division along lines
            q={}; keys=sorted((k for k in num if num[k]),key=lambda k:-sum(a*b for a,b in zip(k,rho2)))
            work={k:num[k] for k in keys}; import heapq
            heap=[(-sum(a*b for a,b in zip(k,rho2)),k) for k in work]; heapq.heapify(heap); done=set()
            while heap:
                _,k=heapq.heappop(heap)
                if k in done: continue
                done.add(k); c=work.get(k,0)
                if not c: continue
                k2=tuple(a-2*b for a,b in zip(k,v)); q[k2]=c; work[k2]=work.get(k2,0)+c; heapq.heappush(heap,(-sum(a*b for a,b in zip(k2,rho2)),k2)); 
                if len(done)>200000: raise ValueError('division is not exact')
            num=Counter(q)
        # numerator / prod(z^v-1) times z^rho: shift back
        res={tuple(a+b for a,b in zip(k,rho2)):c for k,c in num.items() if c}; out.append(res)
    return out
# ---------- monopole side
AB={'-':(1,1),'=':(1,1),'>':(2,1),'<':(1,2),'>>':(3,1),'<<':(1,3)}; FL={'-':'-','=':'=','>':'<','<':'>','>>':'<<','<<':'>>'}
def charged(T,r): return T in 'ua' or (T=='d' and r==1)
def node(kind,r,f,B,K,shift,part,w,mod):
    """w: number standing for the square root of the fugacity (weight w^(2 sum m)), or None"""
    vals=[x for x in range(-2*B,2*B+1) if x%2==shift]; M=np.array(list(itertools.product(vals,repeat=r)),dtype=np.int64); n=len(M)
    V=f*abs(M).sum(1); C=np.zeros((n,K+1),dtype=object); W=0; U=kind in 'ua'
    if kind!='a':
        for i in range(r):
            for j in range(i+1,r): V=V-2*abs(M[:,i]-M[:,j])-(0 if U else 2*abs(M[:,i]+M[:,j]))
    V=V-{'c':4,'b':2,'d':0,'u':0,'a':0}[kind]*abs(M).sum(1)
    for p,s in signed_perms(r):
        neg=sum(x<0 for x in s)
        if U and neg: continue
        if kind=='d' and neg%2!=(1 if part=='odd' else 0): continue
        W+=1; fix=np.ones(n,dtype=bool)
        for i in range(r): fix&=(M[:,p[i]]==s[i]*M[:,i])
        if fix.any(): C[fix]+=np.array(inv_series(det_poly(p,s),K),dtype=object)
    if w is not None: C=C*np.array([w(int(x)) for x in M.sum(1)],dtype=object)[:,None]
    key=np.sort(M,axis=1) if U else np.sort(abs(M),axis=1)
    A,iv=np.unique(key,axis=0,return_inverse=True); iv=np.asarray(iv).reshape(-1)
    CC=np.zeros((len(A),K+1),dtype=object); np.add.at(CC,iv,C); VV=np.zeros(len(A),dtype=np.int64); VV[iv]=V
    return A,VV,(CC%mod if mod else CC),W
def weights(kind,M):
    out=[M[:,i] for i in range(M.shape[1])]
    if kind not in 'ua': out+=[-x for x in out]
    if kind=='b': out.append(np.zeros(len(M),dtype=np.int64))
    return out
def edge(kp,X,k,Q,e):
    a,b=AB[e]; E=np.zeros((len(X),len(Q)),dtype=np.int64); uu=kp in 'ua' and k in 'ua'
    for x in weights(kp,X):
        for y in weights(k,Q): E+=abs(a*x[:,None]+(-1 if uu else 1)*b*y[None,:])
    if e=='=': E*=2
    if kp in 'ua' or k in 'ua': return E
    assert not (E%2).any(); return E//2
def monopole(nodes,edges,shifts,common,K,fug,mod):
    """coefficients of t^0..t^(2K) with fugacities; fug: {node: function of 2J}; mod: prime or 0 (exact)"""
    from fractions import Fraction
    n=len(nodes); nb={i:[] for i in range(n)}
    for i,j,k in edges: nb[i].append((j,k)); nb[j].append((i,FL[k]))
    short=[max([1]+[AB[k][1] for _,k in nb[i]]) for i in range(n)]; mult=max(short)
    tot=[0]*(K+1); parts=[{}]+([{j:'odd' for j in common}] if common else [])
    for sh in shifts:
        for part in parts:
            if part and any(sh[j] for j in part): continue
            norm=1
            def rec(i,p):
                nonlocal norm
                T,r,f=nodes[i]; B=K*mult*(1 if r>2 or T not in 'ua' else 1); M,V,C,W=node(T,r,f,B,K,sh[i],part.get(i,0),fug.get(i),mod); norm*=W; base,co=V.copy(),C.copy()
                for j,k in nb[i]:
                    if j==p: continue
                    Q,bq,cq=rec(j,i); X=bq[:,None]+edge(nodes[j][0],Q,T,M,FL[k]); low=X.min(0); new=np.zeros((len(M),K+1),dtype=object)
                    for e in range(0,4*K+1):
                        jj,ii=np.nonzero((X==low[None,:]+e).T)
                        if not len(jj): continue
                        assert e%4==0,'half-integer steps'
                        S=np.zeros((len(M),K+1),dtype=object); np.add.at(S,jj,cq[ii]); new[:,e//4:]+=S[:,:K+1-e//4]
                    out=np.zeros_like(new)
                    for x in range(K+1): out[:,x:]+=co[:,[x]]*new[:,:K+1-x]
                    base,co=base+low,(out%mod if mod else out)
                return M,base,co
            M,base,co=rec(max(nb,key=lambda x:len(nb[x])),None); v=[0]*(K+1)
            for b_,c_ in zip(base,co):
                for x in range(K+1):
                    if c_[x] and b_+4*x<=4*K: assert b_%4==0; v[int(b_)//4+x]+=c_[x]
            q=norm*len(parts); v=[x*inv(q)%mod for x in v] if mod else [Fraction(x,q) for x in v]; tot=[(a+b)%mod if mod else a+b for a,b in zip(tot,v)]
    return tot
def currents(nodes,edges,shifts,common):
    """charges (doubled) of the operators at t^2, read from one large integer; a node O(2) has no charge"""
    ch=[i for i,(T,r,f) in enumerate(nodes) if charged(T,r) and i not in common]; R=13; bits=16; off=R**len(ch)                    # |2J| <= 6 at t^2
    from fractions import Fraction
    fug={i:(lambda x,k=k:Fraction(2)**(bits*x*R**k)) for k,i in enumerate(ch)}; v=monopole(nodes,edges,shifts,common,1,fug,0); assert v[0]==1
    y=v[1]*Fraction(2)**(bits*off); assert y.denominator==1; y=int(y); out=Counter(); c=0
    while y:
        d=y&((1<<bits)-1); y>>=bits
        if d:
            z=c-off; J=[]
            for _ in ch: e=(z+R//2)%R-R//2; J.append(e); z=(z-e)//R
            assert z==0; out[tuple(J)]+=d
        c+=1
    return ch,out
def embeddings(lam,cur):
    """images of the simple roots of so(N) such that all roots together give the charges.  First one solution and its images under
    the symmetries of the Dynkin diagram (triality for so(8)), then all the others."""
    N=sum(lam); r=N//2; first=None
    for im in embed(lam,cur):
        if first is None:
            first=im; yield im
            if r==4 and N==8:
                for p in ((2,1,0,3),(3,1,2,0)): yield [im[i] for i in p]
            continue
        yield im
def embed(lam,cur):
    N=sum(lam); r=N//2; n=len(next(iter(cur))); simple=[tuple(int(i==k)-int(i==k+1) for i in range(r)) for k in range(r-1)]+[tuple(int(i==r-1)+(int(i==r-2) if N%2==0 else 0) for i in range(r))]
    pos=roots('so',N); cf=[]
    A=np.array(simple,dtype=float).T
    for v in pos: cf.append([int(round(x)) for x in np.linalg.solve(A,np.array(v,dtype=float))])
    keys=list(cur); goal=Counter(cur); order=sorted(range(len(pos)),key=lambda i:sum(cf[i]))
    def rec(k,im):
        cnt=Counter()
        for c in cf:
            if any(c[k:]): continue
            w=tuple(sum(c[i]*im[i][q] for i in range(k)) for q in range(n)); cnt[w]+=1; cnt[tuple(-x for x in w)]+=1
        if any(goal[w]<m for w,m in cnt.items()): return
        if k==r:
            cnt[(0,)*n]+=r
            if cnt==goal: yield im
            return
        for x in keys: yield from rec(k+1,im+[x])
    yield from rec(0,[])
def simple_roots(N):
    r=N//2; return [tuple(int(i==k)-int(i==k+1) for i in range(r)) for k in range(r-1)]+[tuple(int(i==r-1)+(int(i==r-2) if N%2==0 else 0) for i in range(r))]
def refined(lam,nodes,edges,opt,K,seed=1,limit=1200):
    """charged nodes, charges at t^2, the map that works (None if the charges are not those of the roots), and whether the refined series agree"""
    shifts=opt.get('shifts',[(0,)*len(nodes)]); common=opt.get('common',()); ch,cur=currents(nodes,edges,shifts,common)
    rng=random.Random(seed); w=[rng.randrange(2,P-1) for _ in ch]; fug={i:(lambda x,z=z:pow(z,x%(P-1),P)) for i,z in zip(ch,w)}; left=None; r=sum(lam)//2; A=np.linalg.inv(np.array(simple_roots(sum(lam)),dtype=float).T); im0=None
    for count,im in enumerate(embeddings(lam,cur)):
        if count>=limit: break
        im0=im0 or im
        if left is None:
            left=monopole(nodes,edges,shifts,common,K,fug,P); WT=[]
            for D in orbit_weights(tuple(lam),K):
                L=[]
                for wt,m in D.items():
                    c=[int(round(x*2)) for x in A@(np.array(wt,dtype=float)/2)]; assert all(x%2==0 for x in c); L.append((tuple(x//2 for x in c),m))
                WT.append(L)
        sr=[1]*r
        for i,x in enumerate(im):
            for z,e in zip(w,x): sr[i]=sr[i]*pow(z,e%(P-1),P)%P                                                 # value of the simple roots
        top=max(max(map(abs,c)) for L in WT for c,_ in L); pw=[[pow(z,e%(P-1),P) for e in range(-top,top+1)] for z in sr]
        for d,L in enumerate(WT):
            s=0
            for c,m in L:
                v=m
                for q,x in enumerate(c): v=v*pw[q][x+top]%P
                s+=v
            if s%P!=left[d]: break
        else: return ch,cur,im,True
    return ch,cur,im0,False
def job(a):
    row,K=a; lam,name,q,e,opt=row; t=time.time(); lam2=(2,2,2,2) if lam==(3,2,2) else lam
    ch,cur,im,ok=refined(lam2,q,e,opt,K); return row,len(ch),cur,im,ok,time.time()-t
if __name__=='__main__':
    from so7_all import TABLE,MORE,show
    K=int(sys.argv[1])
    with Pool(4) as p:
        for (lam,name,q,e,opt),n,cur,im,ok,t in p.imap(job,[(x,K) for x in TABLE+MORE]):
            print('%-7s %-78s charged nodes %d, %d currents: %s (%.0fs)'%(''.join(map(str,lam)),show(q,e),n,sum(cur.values()),'NOT the roots of so(%d): %s'%(8 if lam==(3,2,2) else 7,dict(cur)) if im is None else 'roots; refined series '+('AGREES through t^%d'%(2*K) if ok else 'DIFFERS'),t),flush=True)
