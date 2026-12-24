"""The few trees whose group of classes has an exponent that divides none of 24, 36, 48, 54 (lines TREE in logs/*_rest.txt).
Every subgroup of classes that has an element of order > 2 is compared with the orbits through t^6: direct sum over the fluxes along the tree.

usage: python3 rest.py > rest.txt"""
import re,sys,os,glob,itertools,time
import numpy as np
from collections import Counter
from multiprocessing import Pool
from copies import MU,SHORT,allowed
H=os.path.dirname(os.path.abspath(__file__)); neg=lambda x:tuple((-z)%1 for z in x); add=lambda a,b:tuple((x+y)%1 for x,y in zip(a,b))
def parse(l):
    m=re.match(r'TREE (\d+) : (.*?) \|(.*)$',l.strip()); V=[]; E=[]
    for w in m[2].split(): a=re.match(r'([dcua])(\d+)(?:\[(\d+)\])?$',w); V.append((a[1],int(a[2]),int(a[3] or 0)))
    for w in m[3].split(): a=re.match(r'(\d+)(-|>>|<<|>|<|=)(\d+)$',w); E.append((int(a[1]),int(a[3]),a[2]))
    return int(m[1]),V,E
def node(T,r,f,x,B,K,L):
    """fluxes (times L) in the Weyl chamber, their exponent without edges, and the Casimir factor as a list of coefficients of t^0..t^(2K)"""
    v=[x+n for n in range(-B-1,B+2) if abs(x+n)<=B]
    if T in 'ua': P=list(itertools.combinations_with_replacement(sorted(v,reverse=True),r))
    else:
        P=list(itertools.combinations_with_replacement(sorted((y for y in v if y>=0),reverse=True),r))
        if T=='d': P+=[c[:-1]+(-c[-1],) for c in P if c[-1]>0]
    A=np.array([[int(y*L) for y in m] for m in P],dtype=np.int64).reshape(-1,r); V=(f-SHORT[T])*abs(A).sum(1); C=np.zeros((len(P),2*K+1),dtype=np.int64)
    if T!='a':
        for i in range(r):
            for j in range(i+1,r): V=V-2*abs(A[:,i]-A[:,j])-(0 if T=='u' else 2*abs(A[:,i]+A[:,j]))
    for n,m in enumerate(P):
        c=[1]+[0]*(2*K)
        for v,k in Counter(m if T in 'ua' else [abs(y) for y in m]).items():
            for q in (range(1,k+1) if v or T in 'ua' else [2*i for i in range(1,k)]+[k] if T=='d' else [2*i for i in range(1,k+1)]):
                for i in range(2*q,2*K+1): c[i]+=c[i-2*q]
        C[n]=c
    return A,V,C
def series(V,E,x,K):
    """coefficients of t^0..t^(2K), None if an exponent is negative"""
    L=int(np.lcm.reduce([z.denominator for z in x])); nb={i:[] for i in range(len(V))}; bd=lambda r:{1:4*K+4,2:2*K+2}.get(r,K+1)
    for i,j,k in E: a,b=MU[k]; w=2 if k=='=' else 1; nb[i].append((j,a,b,w)); nb[j].append((i,b,a,w))
    def rec(i,p):
        T,r,f=V[i]; A,b,C=node(T,r,f,x[i],bd(r),K,L)
        for j,a,c,w in nb[i]:
            if j==p: continue
            Q,bq,Cq=rec(j,i); uu=T in 'ua' and V[j][0] in 'ua'; M=np.zeros((len(A),len(Q)),dtype=np.int64)
            for s in range(A.shape[1]):
                for t in range(Q.shape[1]): y=a*A[:,s][:,None]; z=c*Q[:,t][None,:]; M+=w*(abs(y-z)+(0 if uu else abs(y+z)))
            M+=bq[None,:]; lo=M.min(1); D=M-lo[:,None]; ii,jj=np.nonzero(D<=2*K*L); e=D[ii,jj]; assert not (e%L).any(); e//=L; S=np.zeros_like(C); new=np.zeros_like(C)
            for q in range(2*K+1): h=e==q; np.add.at(S[:,q:],ii[h],Cq[jj[h]][:,:2*K+1-q])
            for q in range(2*K+1): new[:,q:]+=C[:,[q]]*S[:,:2*K+1-q]
            b=b+lo; C=new
        return A,b,C
    A,b,C=rec(max(nb,key=lambda i:len(nb[i])),None); assert not (b%L).any(); b=b//L; h=[0]*(2*K+1)
    if b.min()<0: return None
    for n in np.nonzero(b<=2*K)[0]:
        for q in range(2*K+1-int(b[n])): h[int(b[n])+q]+=int(C[n,q])
    return h
def job(a):
    l,T=a; e,V,E=parse(l); out=[]; mx=max(t[1] for t in T.values()); fine=lambda S:max(z.denominator for y in S for z in y)>2
    for box in itertools.product(*[[1]+([2] if f and f%2==0 else [])+([3] if f and f%3==0 and t=='u' else []) for t,r,f in V]):
        G=allowed(V,E,dict(enumerate(box)))
        if G is None or not fine(G): continue
        c1={}
        for x in G:                                                           # t^2 coefficient of every copy that can take part
            if neg(x) in c1: c1[x]=c1[neg(x)]; continue
            h=series(V,E,x,1); c1[x]=None if h is None or h[1] or h[0]!=(0 if any(x) else 1) else h[2]
        zero=G[0]; assert not any(zero)
        if c1[zero] is None: continue
        cyc=set()
        for g in G:
            c=[g]
            while any(c[-1]): c.append(add(c[-1],g))
            if all(c1[z] is not None for z in c) and sum(c1[z] for z in set(c))<=mx: cyc.add(frozenset(c))
        seen=set(cyc); q=list(cyc)
        while q:                                                              # all sums of cyclic groups
            S=q.pop()
            for c in cyc:
                N=S if c<=S else frozenset(add(a,b) for a in S for b in c)
                if N in seen or any(c1[z] is None for z in N) or sum(c1[z] for z in N)>mx: continue
                seen.add(N); q.append(N)
        out+=[(name,box,S) for S in seen if fine(S) for name,t in T.items() if t[1]==sum(c1[z] for z in S)]
    good=[]; memo={}
    for name,box,S in out:
        t=T[name]; K=len(t)-1
        for x in S:
            k=min(x,neg(x))
            if (box,k) not in memo: memo[box,k]=series(V,E,k,K)
        v=[memo[box,min(x,neg(x))] for x in S]; good.append((name,len(S),all(w is not None and not any(w[1::2]) for w in v) and [sum(c) for c in zip(*v)][::2]==t))
    return l.strip(),good
if __name__=='__main__':
    for f in sorted(glob.glob(os.path.join(H,'logs','*_rest.txt')),key=lambda f:int(os.path.basename(f).split('_')[0])):
        D=os.path.basename(f).split('_')[0]; T={w[0]:[int(x) for x in w[1:]] for w in (l.split() for l in open(os.path.join(H,'T_%s.txt'%D)))}; L=[l for l in open(f) if l.startswith('TREE')]; n=hit=0
        with Pool(4) as p:
            for l,g in p.imap(job,[(l,T) for l in L]):
                n+=len(g)
                for name,k,ok in g:
                    if ok: hit+=1; print('HIT',name,'%d copies'%k,l,flush=True)
        ex=sorted({int(l.split()[1]) for l in L}); print('D=%s: %d trees, exponents %s; %d subgroups with the t^2 coefficient of an orbit, %d agree through t^6'%(D,len(L),ex or '-',n,hit),flush=True)
