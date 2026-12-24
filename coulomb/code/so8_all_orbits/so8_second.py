"""Second, independent check of the so(8) table: whole flux lattice, whole Weyl group, no Weyl chamber and no list of Casimir degrees,
   H = 1/|W| sum_{w in W} sum_{w m = m} t^(2 Delta(m)) / det(1 - t^2 w).
Goes through every lattice copy with integer or half-odd fluxes on which every weight of the matter, box included, is an integer, and says which
copies the table sums.  (B, for (3,2^2,1), also allows fluxes in Z+1/4 and Z+3/4: see so8_B_lattice.py.)"""
import itertools,sys,time,numpy as np
from fractions import Fraction
from functools import lru_cache
from multiprocessing import Pool
from signed_perm import signed_perms,det_poly,inv_series
from so8_all import TABLE,MORE,show
from jm import hseries
ALL=TABLE+MORE
@lru_cache(None)
def node(kind,r,f,B,K,shift,part):
    """part: 'even'/'odd' number of sign changes for SO(2r); otherwise the Weyl group of the group drawn"""
    vals=[x for x in range(-2*B,2*B+1) if x%2==shift]; M=np.array(list(itertools.product(vals,repeat=r)),dtype=np.int64); n=len(M)
    V=f*abs(M).sum(1); C=np.zeros((n,K+1),dtype=object); W=0
    for i in range(r):
        for j in range(i+1,r):
            if kind!='a': V=V-2*abs(M[:,i]-M[:,j])-(0 if kind=='u' else 2*abs(M[:,i]+M[:,j]))      # an adjoint of U(r) cancels the vector multiplet
    V=V-{'c':4,'b':2,'d':0,'u':0,'a':0}[kind]*abs(M).sum(1)
    for p,s in signed_perms(r):
        neg=sum(x<0 for x in s)
        if kind in 'ua' and neg: continue
        if kind=='d' and neg%2!=(1 if part=='odd' else 0): continue
        W+=1; fix=np.ones(n,dtype=bool)
        for i in range(r): fix&=(M[:,p[i]]==s[i]*M[:,i])
        if fix.any(): C[fix]+=np.array(inv_series(det_poly(p,s),K),dtype=object)
    key=np.sort(M,axis=1) if kind in 'ua' else np.sort(abs(M),axis=1)
    A,inv=np.unique(key,axis=0,return_inverse=True); inv=np.asarray(inv).reshape(-1)
    CC=np.zeros((len(A),K+1),dtype=object); np.add.at(CC,inv,C); VV=np.zeros(len(A),dtype=np.int64); VV[inv]=V
    return A,VV,CC,W
def weights(kind,M):
    """twice w(m) for the weights of the vector (fundamental for u and a)"""
    out=[M[:,i] for i in range(M.shape[1])]
    if kind not in 'ua': out+=[-x for x in out]
    if kind=='b': out.append(np.zeros(len(M),dtype=np.int64))
    return out
AB={'-':(1,1),'=':(1,1),'>':(2,1),'<':(1,2)}; FL={'-':'-','=':'=','>':'<','<':'>'}
def edge(kp,P,k,Q,e):
    a,b=AB[e]; E=np.zeros((len(P),len(Q)),dtype=np.int64)
    for x in weights(kp,P):
        for y in weights(k,Q): E+=abs(a*x[:,None]+(-1 if kp in 'ua' and k in 'ua' else 1)*b*y[None,:])
    if e=='=': E*=2
    if kp in 'ua' or k in 'ua': return E                                          # hypermultiplets in fundamental x vector
    assert not (E%2).any(); return E//2                                       # half-hypermultiplets
def coset(nodes,edges,sh,K,part):
    n=len(nodes); nb={i:[] for i in range(n)}; norm=Fraction(1)
    for i,j,k in edges: nb[i].append((j,k)); nb[j].append((i,FL[k]))
    short=[any(k in '<' for _,k in nb[i]) for i in range(n)]
    def rec(i,p):
        """fluxes of node i with everything that hangs from it: representatives, lowest exponent, coefficients"""
        nonlocal norm
        T,r,f=nodes[i]; B=2*K if T in 'ua' or any(short) else K
        M,V,C,W=node(T,r,f,B,K,sh[i],part.get(i,0)); norm/=W; base,co=V.copy(),C.copy()
        for j,k in nb[i]:
            if j==p: continue
            Q,bq,cq=rec(j,i); X=bq[:,None]+edge(nodes[j][0],Q,T,M,FL[k]); low=X.min(0); new=np.zeros((len(M),K+1),dtype=object); half=False
            for e in range(0,4*K+1):
                jj,ii=np.nonzero((X==low[None,:]+e).T)
                if not len(jj): continue
                if e%4: half=True; assert e%4==2; continue
                S=np.zeros((len(M),K+1),dtype=object); np.add.at(S,jj,cq[ii]); new[:,e//4:]+=S[:,:K+1-e//4]
            assert not half
            out=np.zeros_like(new)
            for x in range(K+1): out[:,x:]+=co[:,[x]]*new[:,:K+1-x]
            base,co=base+low,out
        return M,base,co
    M,base,co=rec(max(nb,key=lambda x:len(nb[x])),None); tot={}
    for b_,c_ in zip(base,co):
        for x in range(K+1):
            if c_[x] and b_+4*x<=4*K: tot[int(b_)+4*x]=tot.get(int(b_)+4*x,0)+c_[x]*norm
    return tot
def allowed(nodes,edges):
    out=[]
    for sh in itertools.product((0,1),repeat=len(nodes)):
        good=not any(s and f for s,(T,r,f) in zip(sh,nodes))
        for i,j,e in edges:
            a,b=AB[e]; x,y=sh[i],sh[j]
            if (a*x+b*y)%2 or (nodes[i][0]=='b' and b*y%2) or (nodes[j][0]=='b' and a*x%2): good=False
        if good: out.append(sh)
    return out
def job(a):
    i,K=a; lam,name,q,e,opt=ALL[i]; use=[tuple(s) for s in opt.get('shifts',[(0,)*len(q)])]; com=opt.get('common',()); t=time.time(); lines=[]; tot=[0]*(K+1)
    for sh in sorted(set(allowed(q,e))|set(use)):
        parts=[{}]+([{j:'odd' for j in com}] if com else []); H={}
        for p in parts:
            for k,v in coset(q,e,sh,K,p).items(): H[k]=H.get(k,0)+v/len(parts)
        odd={k:v for k,v in H.items() if k%4 and v}; h=[H.get(4*j,0) for j in range(K+1)]; assert all(Fraction(x).denominator==1 for x in h); h=[int(x) for x in h]
        lines.append('      copy %s %s %s%s'%(sh,'summed' if sh in use else 'allowed but NOT summed',h,' odd powers %s'%sorted(odd) if odd else ''))
        if sh in use: tot=[x+y for x,y in zip(tot,h)]
    ex=list(hseries('so',lam,K))
    return '%s  %s  %s\n%s\n      total %s (%.0fs)'%(lam,show(q,e),'AGREES through t^%d'%(2*K) if tot==ex else 'DIFFERS from %s'%ex,'\n'.join(lines),tot,time.time()-t)
if __name__=='__main__':
    K=int(sys.argv[1]); idx=[int(x) for x in sys.argv[2].split(',')] if len(sys.argv)>2 else range(len(ALL))
    with Pool(4) as p:
        for s in p.imap(job,[(i,K) for i in idx]): print(s,flush=True)
