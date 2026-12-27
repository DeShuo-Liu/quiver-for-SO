"""Charge check.  (1) The topological charges of the operators at t^2 must be the roots of so(N) restricted to a subtorus.  (2) With this embedding the series with charges
must be the character of the functions on the (normalised) orbit closure, order by order through t^(2K), at a random point modulo p = 2^31-1.
Orbit side: sum over the Weyl group for the resolution G x_P n_2 of the closure, at points s^(rho) z of the full torus; the value at s = 1 by interpolation in s."""
import itertools,random,subprocess,os
import paths
import numpy as np
from collections import Counter
from functools import lru_cache
from jm import roots
from signed_perm import signed_perms
from cls import nbrs
H=os.path.dirname(os.path.abspath(__file__)); MP=2**31-1
AB={'-':(1,1),'=':(1,1),'>':(2,1),'<':(1,2),'>>':(3,1),'<<':(1,3)}
def charged(x): return x[0] in 'ua' or (x[0]=='d' and x[1]==1)
def txt(N,E): return ' '.join('%s%d%s'%(T,r,'[%d]'%f if f else '') for T,r,f in N)+'|'+' '.join('%d%s%d'%(i,s,j) for i,j,s in E)
# ---------- charges at t^2
def currents(N,E,sh):
    n=len(N); nb=nbrs(n,E); ch=[i for i in range(n) if charged(N[i])]; pos={i:k for k,i in enumerate(ch)}; q=len(ch); zero=(0,)*q
    sc=[0]*n; sc[0]=1; st=[0]
    while st:
        i=st.pop()
        for s,j in nb[i]:
            if not sc[j]: sc[j]=sc[i]*AB[s][1]/AB[s][0]; st.append(j)
    mn=min(sc); sc=[x/mn for x in sc]; mx=max(sc); tot=Counter()
    for s in sh:
        def pts(i):
            T,r,f=N[i]; U=T in 'ua'; cut=int(2*mx/sc[i]+1e-9)
            if cut%2!=s[i]: cut-=1
            v=[a for a in range(s[i],max(cut,s[i])+1,2)]; v+=[-a for a in v if a and U]; out=[]
            for x in itertools.combinations_with_replacement(sorted(v,reverse=True),r):
                V=0
                for a in range(r):
                    for b in range(a+1,r): V-=2*abs(x[a]-x[b])+(0 if U else 2*abs(x[a]+x[b]))
                F=sum(map(abs,x)); V-={'c':4,'b':2,'d':0,'u':0,'a':0}[T]*F
                if T=='a': V=0
                c=Counter()
                if i in pos:
                    J=[0]*q; J[pos[i]]=sum(x); c[tuple(J)]+=1
                    if T=='d' and x[0]: J[pos[i]]=-x[0]; c[tuple(J)]+=1
                else: c[zero]=2 if T=='d' and all(x) else 1
                out.append((x,V+f*F,c))
            return out
        def ed(a,b,k,x,y):
            ka,kb=AB[k]; uu=a[0] in 'ua' and b[0] in 'ua'; v=0
            for p in x:
                for r in y: v+=abs(ka*p-kb*r) if uu else abs(ka*p+kb*r)+abs(ka*p-kb*r)
            if a[0]=='b': v+=kb*sum(map(abs,y))
            if b[0]=='b': v+=ka*sum(map(abs,x))
            return v*(2 if k=='=' else 1)
        def rec(i,p):                                     # list of (flux, 2E, charges of the states with E <= 2 above ... kept as {E: Counter})
            P=pts(i); cur=[(x,{V:c}) for x,V,c in P]
            for k,j in nb[i]:
                if j==p: continue
                Q=rec(j,i); new=[]
                for x,D in cur:
                    S={}
                    for y,DD in Q:
                        e=ed(N[i],N[j],k,x,y)
                        for E2,c in DD.items(): S.setdefault(E2+e,Counter()).update(c)
                    m=min(S); S={a:c for a,c in S.items() if a<=m+4}; D2={}
                    for a,c in D.items():
                        for b,d in S.items():
                            z=D2.setdefault(a+b,Counter())
                            for u,v in c.items():
                                for w,t in d.items(): z[tuple(g+h for g,h in zip(u,w))]+=v*t
                    new.append((x,D2))
                cur=new
            return cur
        for x,D in rec(max(range(n),key=lambda a:len(nb[a])),-1):
            for a,c in D.items():
                if a==4: tot.update(c)
    # flux zero: Casimirs of degree one (fluxes are doubled, so 2E = 4 is t^2)
    tot[zero]+=q
    return ch,tot
# ---------- embedding of the charges
def simple(N):
    r=N//2; return [tuple(int(i==k)-int(i==k+1) for i in range(r)) for k in range(r-1)]+[tuple(int(i==r-1)+(int(i==r-2) if N%2==0 else 0) for i in range(r))]
def embed(N,cur):
    r=N//2; n=len(next(iter(cur))); S=simple(N); A=np.array(S,dtype=float).T; pos=roots('so',N); cf=[[int(round(x)) for x in np.linalg.solve(A,np.array(v,dtype=float))] for v in pos]
    goal=Counter({k:v for k,v in cur.items() if v}); lev=[[c for c in cf if max(i for i in range(r) if c[i])==k] for k in range(r)]
    keys=sorted(goal,key=lambda k:-goal[k])
    def rec(k,im,cnt):
        if k==r:
            c=Counter(cnt); c[(0,)*n]+=r
            if all(c[x]==goal[x] for x in set(c)|set(goal)): yield im
            return
        for x in keys:
            I=im+[x]; c2=Counter(cnt); ok=True
            for c in lev[k]:
                w=tuple(sum(c[i]*I[i][q] for i in range(k+1)) for q in range(n)); m=tuple(-y for y in w); c2[w]+=1; c2[m]+=1
                if c2[w]>goal.get(w,0) or c2[m]>goal.get(m,0): ok=False; break
            if ok: yield from rec(k+1,I,c2)
    yield from rec(0,[],Counter())
# ---------- orbit side
def pwv(a,e): return pow(int(a),int(e)%(MP-1),MP)
@lru_cache(None)
def weyl(N):
    r=N//2; W=[(p,s) for p,s in signed_perms(r) if N%2 or sum(x<0 for x in s)%2==0]
    return np.array([p for p,s in W]),np.array([s for p,s in W])
def powv(a,e):
    a=a.copy()%MP; r=np.ones_like(a)
    while e: 
        if e&1: r=r*a%MP
        a=a*a%MP; e>>=1
    return r
def character(lam,z,K):
    """coefficients of t^0, t^2, ..., t^(2K) at the torus element z (list of values of the simple roots; the roots must not be 1)"""
    N=sum(lam); r=N//2; pos=roots('so',N); h=sorted([a-1-2*i for a in lam for i in range(a)],reverse=True)[:r]
    allr=pos+[tuple(-x for x in v) for v in pos]; g2=[v for v in allr if sum(x*y for x,y in zip(v,h))>=2]
    S=simple(N); A=np.linalg.inv(np.array(S,dtype=float).T); cf=lambda v:[int(round(x)) for x in A@np.array(v,dtype=float)]
    val={v:1 for v in allr}
    for v in allr:
        y=1
        for a,e in zip(z,cf(v)): y=y*pwv(a,e)%MP
        val[v]=y
    P,s=weyl(N); m=len(P); idx={v:i for i,v in enumerate(allr)}; vals=np.array([val[v] for v in allr],dtype=np.int64)
    def image(v):                                              # value of z^(w v) for all w
        x=np.array(v); out=np.zeros((m,r),dtype=np.int64)
        for i in range(r): out[np.arange(m),P[:,i]]=s[:,i]*x[i]
        code=((out+1)*(3**np.arange(r))).sum(1); return code
    tab=np.zeros(3**r,dtype=np.int64)
    for v in allr: tab[sum((x+1)*3**i for i,x in enumerate(v))]=val[v]
    den=np.ones(m,dtype=np.int64)
    for v in pos: den=den*((1-tab[image(tuple(-x for x in v))])%MP)%MP
    res=powv(den,MP-2); ser=np.zeros((K+1,m),dtype=np.int64); ser[0]=res
    for v in g2:
        y=tab[image(v)]
        for k in range(1,K+1): ser[k]=(ser[k]+ser[k-1]*y)%MP
    return [int(x.sum()%MP) if m<2**31 else None for x in ser]
def orbit_series(lam,im,w,K,rng):
    """series at the point of the subtorus given by w (square roots of the fugacities of the charged nodes), simple root i -> charge im[i]"""
    N=sum(lam); r=N//2; z=[1]*r
    for i,x in enumerate(im):
        for a,e in zip(w,x): z[i]=z[i]*pwv(a,e)%MP
    ht=max(sum(int(round(c)) for c in np.linalg.solve(np.array(simple(N),dtype=float).T,np.array(v,dtype=float))) for v in roots('so',N)); n=2*ht*K+1; xs=[]; ys=[]
    while len(xs)<n:
        s=rng.randrange(2,MP-1)
        if s in xs: continue
        zz=[a*s%MP for a in z]; ys.append([a*pwv(s,ht*K)%MP for a in character(lam,zz,K)]); xs.append(s)
    out=[0]*(K+1)
    for i in range(n):                                         # Lagrange at s = 1
        a=b=1
        for j in range(n):
            if j!=i: a=a*((1-xs[j])%MP)%MP; b=b*((xs[i]-xs[j])%MP)%MP
        c=a*pow(b,MP-2,MP)%MP
        for k in range(K+1): out[k]=(out[k]+c*ys[i][k])%MP
    return out
def serz(N,E,sh,w,K):
    l=txt(N,E)+'|'+';'.join(' '.join(map(str,s)) for s in sh)+'|'+' '.join(map(str,w)); p=subprocess.run([H+'/serz',str(K)],input=l+'\n',capture_output=True,text=True); assert p.returncode==0,p.stderr
    v=[int(x) for x in p.stdout.split()]; assert not any(v[1::2]); return v[::2]
def refined(lam,N,E,sh,K,seed=1,limit=60):
    """'ok', 'wrong symmetry' or 'charges differ'"""
    rng=random.Random(seed); ch,cur=currents(N,E,sh); D=sum(cur.values()); n=sum(lam)
    if D!=n*(n-1)//2: return 'currents %d'%D,ch,cur
    w=[rng.randrange(2,MP-1) for _ in ch]; W=[1]*len(N)
    for i,a in zip(ch,w): W[i]=a
    left=None; k=0
    if not ch: return 'no charges',ch,cur
    for im in embed(n,cur):
        if left is None: left=serz(N,E,sh,W,K)
        # quick comparison at t^4 first
        for KK in ((2,K) if K>2 else (K,)):
            right=orbit_series(lam,im,w,KK,rng)
            if right!=left[:KK+1]: break
        else: return 'ok',ch,cur
        k+=1
        if k>=limit: return 'charges differ (%d embeddings tried)'%k,ch,cur
    return ('wrong symmetry' if k==0 else 'charges differ'),ch,cur
if __name__=='__main__':
    import time
    d=lambda r,f=0:('d',r,f); c=lambda r,f=0:('c',r,f); u=lambda r,f=0:('u',r,f)
    for lam,N,E,sh in [((3,2,2,1),[u(1),u(2),u(3),c(1),u(1)],[(0,1,'-'),(1,2,'-'),(2,3,'>'),(4,3,'>')],[(0,0,0,0,0),(1,1,1,0,1)]),((2,2,2,2),[d(1),c(1),d(2,2),c(1),d(1)],[(0,1,'-'),(1,2,'-'),(2,3,'-'),(3,4,'-')],[(0,)*5]),
                       ((3,3,2,2),[u(4),u(2),u(3),u(2,1),u(3,2)],[(0,1,'-'),(0,2,'-'),(2,3,'-'),(0,4,'-')],[(0,)*5]),((3,2,2,1,1,1),[u(4),u(1),u(3),u(2),u(1),c(1)],[(0,1,'-'),(0,2,'-'),(2,3,'-'),(3,4,'-'),(0,5,'>')],[(0,)*6,(1,1,1,1,1,0)])]:
        t=time.time(); r=refined(lam,N,E,sh,4); print(lam,txt(N,E),r[0],len(r[1]),'charged nodes',sum(r[2].values()),'currents %.1fs'%(time.time()-t))
