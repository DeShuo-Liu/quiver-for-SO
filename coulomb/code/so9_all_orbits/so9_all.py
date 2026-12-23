"""Coulomb branch quivers for every nilpotent orbit closure of so(9): one program for the whole table.
Monopole formula  H(t) = sum over fluxes t^(2 Delta) P(t;m)  for chains with ordinary and double edges.
  node  d r: SO(2r)   b r: SO(2r+1)   c r: Sp(r)   u r: U(r);   f = number of half-hypers in the vector/fundamental (for u: number of flavours)
  edge  '-' ordinary, '>' double with the left node long, '<' double with the right node long
  2 Delta = sum of  node  d: -2 sum|m_i+-m_j|, b: the same -2 sum|m_i|, c: the same -4 sum|m_i|, u: -2 sum|m_i-m_j|;  box f sum|m_i|;
            edge 1/2 sum_{w,w'} |a w(m)+b w'(q)|, (a,b)=(1,1),(2,1),(1,2);  between two u nodes sum|a m_i-b q_j|
  shifts: list of lattice cosets that are summed; 1 at position i = fluxes of node i in Z+1/2
  common: positions of SO(2r) nodes whose reflections are gauged together (gauge group S(O x O))
All arithmetic with integers; fluxes are stored doubled, exponents as 2*(2 Delta)."""
import itertools,sys,time,os
import numpy as np
from collections import Counter
from functools import lru_cache
sys.path[:0]=[os.path.dirname(os.path.abspath(__file__)),os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')]
from jm import hseries,dimorb
@lru_cache(None)
def pts(T,r,s,B):
    """doubled fluxes in the Weyl chamber with |2m_i|<=2B and sum|m_i|<=B+2 (rank one: no bound on the sum)"""
    top=2*B; S=2*B+4 if r>1 else top; out=[]
    def rec(cur,mx,rem):
        if len(cur)==r:
            out.append(tuple(cur)); return
        if T=='u': rng=range(min(mx,rem),-min(top,rem)-1,-1)
        else: rng=range(min(mx,rem),-1,-1)
        for v in rng:
            if (v-s)%2==0: rec(cur+[v],v,rem-abs(v))
    rec([],top,S)
    if T=='d': out=[q for p in out for q in ([p] if p[-1]==0 else [p,p[:-1]+(-p[-1],)])]
    return np.array(out,dtype=np.int64).reshape(-1,r)
def series(den,num,K):
    c=[1]+[0]*K
    for d in den:
        for i in range(d,K+1): c[i]+=c[i-d]
    for d in num:                                                     # factor (1-x^d)
        for i in range(K,d-1,-1): c[i]-=c[i-d]
    return c
@lru_cache(None)
def node(T,r,f,s,B,K,refl=False):
    P=pts(T,r,s,B)
    if refl: P=P[P[:,-1]==0]                                          # fluxes fixed by the reflection of the last coordinate
    A=abs(P).sum(1); V=np.zeros(len(P),dtype=np.int64)
    for i in range(r):
        for j in range(i+1,r): V-=2*abs(P[:,i]-P[:,j])+(0 if T=='u' else 2*abs(P[:,i]+P[:,j]))
    V+=(f-{'u':0,'d':0,'b':2,'c':4}[T])*A
    C=[]
    for p in P:
        den=[];num=[]
        for v,k in Counter(p if T=='u' else [abs(x) for x in p]).items():
            if v or T=='u': den+=range(1,k+1)
            elif T=='d':
                den+=[2*i for i in range(1,k)]
                if refl: den.append(2*k); num.append(k)               # 1/(1+x^k)
                else: den.append(k)
            else: den+=[2*i for i in range(1,k+1)]
        C.append(series(den,num,K))
    return P,V,np.array(C,dtype=object)
def edge(P,Tp,Q,Tq,k):
    a,b={'-':(1,1),'>':(2,1),'<':(1,2)}[k]; E=np.zeros((len(P),len(Q)),dtype=np.int64)
    for i in range(P.shape[1]):
        for j in range(Q.shape[1]):
            x=a*P[:,i][:,None]; y=b*Q[:,j][None,:]; E+=abs(x-y)+(0 if Tp=='u' and Tq=='u' else abs(x+y))
    if Tp=='b': E+=b*abs(Q).sum(1)[None,:]
    if Tq=='b': E+=a*abs(P).sum(1)[:,None]
    return E
def sector(nodes,edges,shift,K,Bs,refl=()):
    """Laurent series of one coset: dictionary {2*(2 Delta): coefficient}"""
    for i,(T,r,f) in enumerate(nodes):
        P,V,C=node(T,r,f,shift[i],Bs[i],K,i in refl)
        if i==0: base,co=V.copy(),C.copy()
        else:
            X=base[:,None]+edge(Pp,Tp,P,T,edges[i-1]); nb=X.min(0); new=np.zeros((len(P),2*K+1),dtype=object)
            for e in range(0,4*K+1):
                hit=(X==nb[None,:]+e)
                if not hit.any(): continue
                assert e%2==0
                jj,ii=np.nonzero(hit.T); S=np.zeros((len(P),co.shape[1]),dtype=object); np.add.at(S,jj,co[ii])
                n=min(co.shape[1],(2*K+1-e//2+1)//2)
                for x in range(n): new[:,e//2+2*x]+=S[:,x]
            assert not new[:,1::2].any() , 'half steps'
            new=new[:,0::2]; out=np.zeros_like(new)
            for x in range(K+1): out[:,x:]+=C[:,[x]]*new[:,:K+1-x]
            base,co=nb+V,out
        Pp,Tp=P,T
    H=Counter()
    for j in range(len(base)):
        for x in range(K+1):
            if co[j,x] and base[j]+4*x<=4*K: H[int(base[j])+4*x]+=co[j,x]
    return H
def hilbert(nodes,edges,K,shifts=None,common=(),extra=0):
    n=len(nodes); shifts=shifts or [(0,)*n]
    # flux cutoff: K for nodes that are never on the short side, 2K for the others
    long=[1]*n
    for i in range(1,n): long[i]=long[i-1]*(2 if edges[i-1]=='>' else 1)
    Bs=[(2 if (i and edges[i-1]=='>') or any(edges[j]=='>' for j in range(i)) or (i<n-1 and edges[i]=='<') or (nodes[i][0]=='u') else 1)*K+extra for i in range(n)]
    tot=Counter(); reps=[()]+([tuple(common)] if common else [])
    for s in shifts:
        for rf in reps:
            if rf and any(s[i] for i in rf): continue
            for e,v in sector(nodes,edges,s,K,Bs,rf).items(): tot[e]+=v
    h=[tot.get(4*i,0) for i in range(K+1)]; assert all(v==0 or e%4==0 for e,v in tot.items()),'odd powers'
    if reps[-1]: assert all(x%2==0 for x in h); h=[x//2 for x in h]
    return h
d=lambda r,f=0:('d',r,f); c=lambda r,f=0:('c',r,f); b=lambda r,f=0:('b',r,f); u=lambda r,f=0:('u',r,f)
o=lambda q:'-'*(len(q)-1)
T=[d(1),c(1),d(2)]
TABLE=[   # orbit, nodes, edges, options
 ((9,),T+[c(2),d(3),c(3),d(4,8)],None,{}),
 ((7,1,1),T+[c(2),d(3),c(3,1),b(3,6)],None,{}),
 ((5,3,1),T+[c(2),d(3),c(3,3),b(2,2)],None,{}),
 ((5,2,2),T+[c(2),d(3,2),c(2),d(2,2)],None,{}),
 ((4,4,1),T+[c(2),d(3),d(3,2),c(1)],None,{}),
 ((5,1,1,1,1),T+[c(2,1),b(2),c(2),b(2,4)],None,{}),
 ((3,3,3),T+[c(2),d(3,2),c(2,1),b(1)],None,{}),
 ((3,3,1,1,1),T+[c(2,1),b(2),c(2,2),b(1)],None,{}),
 ((3,2,2,1,1),T+[c(2,2),d(2),c(1),d(1)],None,dict(common=(4,6))),
 ((2,2,2,2,1),T+[d(2),c(1),d(1)],None,{}),
 ((2,2,2,2,1),[u(1),u(2),u(3),u(2,1)],'-->',{}),
 ((2,2,2,2,1),[u(1),u(2),u(3),c(1),d(1)],'-->-',dict(shifts=[(0,0,0,0,0),(1,1,1,0,0)])),
 ((3,1,1,1,1,1,1),[d(1),c(1,1),b(1),c(1),b(1),c(1),b(1,2)],None,{}),
 ((3,1,1,1,1,1,1),[u(2,2),u(2),u(2),u(1)],'-->',{}),
 ((2,2,1,1,1,1,1),[d(1),c(1,1),b(1),c(1,1),c(1),d(1)],'---<>',dict(shifts=[(0,)*6,(0,0,0,0,1,0)])),
 ((2,2,1,1,1,1,1),[d(1),c(1,2),c(1,2),c(1,2),c(1,2),d(1)],None,{}),
 ((2,2,1,1,1,1,1),[u(1),u(2,1),u(2),u(1)],'-->',{}),
]
NM={'d':lambda r:'SO(%d)'%(2*r),'b':lambda r:'SO(%d)'%(2*r+1),'c':lambda r:'Sp(%d)'%r,'u':lambda r:'U(%d)'%r}
def show(nodes,edges):
    s=''
    for i,(T_,r,f) in enumerate(nodes): s+=({'-':' - ','>':' => ','<':' <= '}[edges[i-1]] if i else '')+NM[T_](r)+('[%d]'%f if f else '')
    return s
def job(a):
    (lam,q,e,opt),K=a; e=e or o(q); t=time.time(); h=hilbert(q,e,K,**opt); x=list(hseries('so',lam,K)); n=next((i for i in range(K+1) if h[i]!=x[i]),None)
    return lam,sum(z[1] for z in q),dimorb('so',lam)//2,show(q,e),opt,h,x,n,time.time()-t
if __name__=='__main__':
    from multiprocessing import Pool
    K=int(sys.argv[1]); L=[(x,K) for x in TABLE]
    if len(sys.argv)>2: L=[(TABLE[int(i)],K) for i in sys.argv[2].split(',')]
    with Pool(4) as p:
        for lam,r,D,s,opt,h,x,n,t in p.imap(job,L):
            print('%-22s rank %2d (dim_H %2d)  %-75s %s %s  %s (%.0fs)'%(lam,r,D,s,opt or '','agrees through t^%d'%(2*K) if n is None else 'DIFFERS at t^%d: %s vs %s'%(2*n,h[:6],x[:6]),h[:4],t),flush=True)
