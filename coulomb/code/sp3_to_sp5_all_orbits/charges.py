"""Charge check for sp(n).  (1) The topological charges of the operators at t^2 must be the roots of sp(n) restricted to a subtorus.  (2) With this embedding the series
of the quiver with charges must be the character of the functions on the (normalised) orbit closure, order by order through t^(2K), at a random point modulo 2^31-1.
nodes    (letter, rank, box): d r, c r, u r = SO(2r), Sp(r), U(r);  a r = U(r) with an adjoint;  e r = Sp(r) with a second-rank antisymmetric
edges    (i, j, s): - ordinary, = ordinary counted twice, > and < double with the open side at the long node, R and L the same counted twice, >> and << triple
A closed loop is allowed if one node of rank one lies on it: the sum over its flux is done last."""
import itertools,random
from collections import Counter
from orbit_characters import F
MP=2**31-1
AB={'-':(1,1,1),'=':(1,1,2),'>':(2,1,1),'<':(1,2,1),'R':(2,1,2),'L':(1,2,2),'>>':(3,1,1),'<<':(1,3,1)}; REV={'-':'-','=':'=','>':'<','<':'>','R':'L','L':'R','>>':'<<','<<':'>>'}
isU=lambda T:T in 'ua'
def charged(x): return isU(x[0]) or (x[0]=='d' and x[1]==1)
def pwv(a,e): return pow(int(a),int(e)%(MP-1),MP)
def nbrs(n,E):
    nb=[[] for _ in range(n)]
    for i,j,s in E: nb[i].append((s,j)); nb[j].append((REV[s],i))
    return nb
def scales(N,E):
    """length of every node: 2 x flux x scale = level at which it enters"""
    n=len(N); nb=nbrs(n,E); sc=[0]*n; sc[0]=1.0; st=[0]
    while st:
        i=st.pop()
        for s,j in nb[i]:
            v=sc[i]*AB[s][1]/AB[s][0]
            if not sc[j]: sc[j]=v; st.append(j)
            assert abs(sc[j]-v)<1e-9
    m=min(sc); return [x/m for x in sc]
def points(T,r,cut,s):
    v=[x for x in range(-cut,cut+1) if x%2==s%2]
    if not isU(T): v=[x for x in v if x>=0]
    return list(itertools.combinations_with_replacement(sorted(v,reverse=True),r))
def vec(T,r,f,x):                                              # 4 Delta of vector, letters and box; x = 2 x fluxes
    V=0
    for i in range(r):
        for j in range(i+1,r): V-=2*(abs(x[i]-x[j])+(0 if isU(T) else abs(x[i]+x[j])))
    S=sum(map(abs,x))
    if T in 'ae': V=0
    if T in 'ce': V-=4*S
    return V+f*S
def edge(A,B,s,x,y):
    a,b,m=AB[s]; uu=isU(A[0]) and isU(B[0]); v=0
    for p in x:
        for q in y: v+=abs(a*p-b*q) if uu else abs(a*p-b*q)+abs(a*p+b*q)
    return m*v
def dress(T,r,x,w,M,k=1):                                      # polynomial in t, times the charge; k identical nodes that are exchanged: Casimirs at t^(2k d)
    c=Counter(x if isU(T) else map(abs,x)); d=[0]*(M+1); S=sum(x)
    if isU(T): d[0]=pwv(w,S)
    elif T=='d' and all(x): d[0]=(pwv(w,S)+pwv(w,-S))%MP if r==1 else 2
    else: d[0]=1
    def mul(g):
        g*=2*k
        for i in range(g,M+1): d[i]=(d[i]+d[i-g])%MP
    for v,q in c.items():
        if isU(T) or v:
            for j in range(1,q+1): mul(j)
        elif T=='d':
            for j in range(1,q): mul(2*j)
            mul(q)
        else:
            for j in range(1,q+1): mul(2*j)
    return d
def cutnode(N,E):
    """None for a tree, otherwise a node of rank one whose removal leaves trees"""
    n=len(N)
    if len(E)==n-1: return None
    for L in sorted(range(n),key=lambda i:N[i][1]):
        if N[L][1]>1: break
        if all(sum(1 for a,b,_ in E if a in c and b in c)==len(c)-1 for c in comps(N,E,L)): return L
    raise ValueError('no cut node')
def comps(N,E,L):
    nb=nbrs(len(N),E); seen={L}; out=[]
    for i in range(len(N)):
        if i in seen: continue
        st=[i]; seen.add(i); c=[i]
        while st:
            for s,j in nb[st.pop()]:
                if j not in seen: seen.add(j); st.append(j); c.append(j)
        out.append(c)
    return out
def series(N,E,sh,K,w=None,k=None,ed=None):
    """coefficients of t^0 ... t^(2K), node i has the square root w[i] of its fugacity.  k[i]: this node stands for k identical nodes that are exchanged, ed[e]: the same for edges"""
    n=len(N); M=2*K; nb=nbrs(n,E); w=w or [1]*n; k=k or [1]*n; sc=scales(N,E); mx=max(sc); L=cutnode(N,E); mult={(i,j):m for (i,j,_),m in zip(E,ed or [1]*len(E))}; mult.update({(j,i):m for (i,j),m in list(mult.items())})
    C=[list(range(n))] if L is None else comps(N,E,L); tot=[0]*(M+1)
    for s in sh:
        P=[]; D=[]
        for i in range(n):
            cut=int(2*K*mx/sc[i]+1e-9); P.append(points(N[i][0],N[i][1],cut,s[i])); D.append([(k[i]*vec(*N[i],x),dress(N[i][0],N[i][1],x,w[i],M,k[i])) for x in P[i]])
        for q,(vq,dq) in (zip(P[L],D[L]) if L is not None else [(None,(0,[1]+[0]*M))]):
            res={vq:list(dq)}
            for c in C:
                def rec(i,p):
                    ch=[(t,j,rec(j,i)) for t,j in nb[i] if j!=p and j!=L]; pot=[t for t,j in nb[i] if j==L]; out=[]
                    for x,(v,d) in zip(P[i],D[i]):
                        base=v+sum(mult[i,L]*edge(N[i],N[L],t,x,q) for t in pot); cur=d
                        for t,j,Q in ch:
                            m=mult[i,j]; e=[b+m*edge(N[i],N[j],t,x,y) for y,(b,_) in zip(P[j],Q)]; lo=min(e); S=[0]*(M+1)
                            for h,(_,u) in zip(e,Q):
                                h-=lo
                                if h>2*M: continue
                                assert h%2==0; h//=2
                                for g in range(M+1-h): S[g+h]+=u[g]
                            base+=lo; cur=[sum(cur[a]*S[g-a] for a in range(g+1))%MP for g in range(M+1)]
                        out.append((base,cur))
                    return out
                T=rec(c[0],-1); lo=min(b for b,_ in T); S=[0]*(M+1)
                for b,u in T:
                    h=b-lo
                    if h>2*M: continue
                    assert h%2==0; h//=2
                    for g in range(M+1-h): S[g+h]=(S[g+h]+u[g])%MP
                res={a+lo:[sum(z[x]*S[g-x] for x in range(g+1))%MP for g in range(M+1)] for a,z in res.items()}
            for a,z in res.items():
                assert a%2==0; h=a//2
                for g in range(M+1):
                    if z[g] and g+h<=M: assert g+h>=0; tot[g+h]=(tot[g+h]+z[g])%MP
    return tot
def currents(N,E,sh):
    """charges of the operators at t^2, from the series with two random sets of fugacities?  No: direct enumeration with the charges kept"""
    n=len(N); nb=nbrs(n,E); ch=[i for i in range(n) if charged(N[i])]; q=len(ch); zero=(0,)*q; sc=scales(N,E); mx=max(sc); L=cutnode(N,E); tot=Counter()
    C=[list(range(n))] if L is None else comps(N,E,L)
    def state(i,x):
        T,r,f=N[i]; c=Counter()
        if i in ch:
            J=[0]*q; J[ch.index(i)]=sum(x); c[tuple(J)]+=1
            if T=='d' and x[0]: J[ch.index(i)]=-x[0]; c[tuple(J)]+=1
        else: c[zero]=2 if T=='d' and all(x) else 1
        return c
    def conv(A,B,lim):
        o={}
        for a,c in A.items():
            for b,d in B.items():
                if a+b>lim: continue
                z=o.setdefault(a+b,Counter())
                for u,v in c.items():
                    for y,t in d.items(): z[tuple(g+h for g,h in zip(u,y))]+=v*t
        return o
    for s in sh:
        P=[points(N[i][0],N[i][1],int(2*mx/sc[i]+1e-9),s[i]) for i in range(n)]; V=[[vec(*N[i],x) for x in P[i]] for i in range(n)]
        for q0,vq in (zip(P[L],V[L]) if L is not None else [(None,0)]):
            res={vq:state(L,q0) if L is not None else Counter({zero:1})}
            for c in C:
                def rec(i,p):
                    pot=[t for t,j in nb[i] if j==L]; ch2=[(t,j,rec(j,i)) for t,j in nb[i] if j!=p and j!=L]; out=[]
                    for x,v in zip(P[i],V[i]):
                        D={v+sum(edge(N[i],N[L],t,x,q0) for t in pot):state(i,x)}
                        for t,j,Q in ch2:
                            S={}
                            for y,DD in zip(P[j],Q):
                                e=edge(N[i],N[j],t,x,y)
                                for a,z in DD.items(): S.setdefault(a+e,Counter()).update(z)
                            m=min(S); D=conv(D,{a:z for a,z in S.items() if a<=m+4},10**9)
                        out.append(D)
                    return out
                S={}
                for D in rec(c[0],-1):
                    for a,z in D.items(): S.setdefault(a,Counter()).update(z)
                m=min(S); res=conv(res,{a:z for a,z in S.items() if a<=m+4},10**9)
            tot.update(res.get(4,Counter()))
    tot[zero]+=q; return ch,tot
# ---------- embedding of the charges in the roots of sp(n)
def simple(n): return [tuple(int(i==k)-int(i==k+1) for i in range(n)) for k in range(n-1)]+[tuple(2*int(i==n-1) for i in range(n))]
def positive(n): return [tuple(int(k==i)-int(k==j) for k in range(n)) for i in range(n) for j in range(i+1,n)]+[tuple(int(k==i)+int(k==j) for k in range(n)) for i in range(n) for j in range(i,n)]
def coef(v):                                                   # coefficients on the simple roots
    c=[sum(v[:i+1]) for i in range(len(v))]; assert c[-1]%2==0; c[-1]//=2; return c
def embed(n,cur):
    q=len(next(iter(cur))); goal=Counter({k:v for k,v in cur.items() if v}); cf=[coef(v) for v in positive(n)]; lev=[[c for c in cf if max(i for i in range(n) if c[i])==k] for k in range(n)]; keys=sorted(goal,key=lambda k:-goal[k])
    def rec(k,im,cnt):
        if k==n:
            c=Counter(cnt); c[(0,)*q]+=n
            if all(c[x]==goal[x] for x in set(c)|set(goal)): yield im
            return
        for x in keys:
            I=im+[x]; c2=Counter(cnt); good=True
            for c in lev[k]:
                w=tuple(sum(c[i]*I[i][g] for i in range(k+1)) for g in range(q)); m=tuple(-y for y in w); c2[w]+=1; c2[m]+=1
                if c2[w]>goal.get(w,0) or c2[m]>goal.get(m,0): good=False; break
            if good: yield from rec(k+1,I,c2)
    yield from rec(0,[],Counter())
def orbit(lam,im,w,K):
    """character of the functions on the closure at the point of the subtorus given by w, simple root i -> charge im[i]"""
    n=sum(lam)//2; y=[1]*n
    for i,x in enumerate(im):
        for a,e in zip(w,x): y[i]=y[i]*pwv(a,e)%MP
    A=F(lam,K); memo={}
    def orb(d):
        if d not in memo:
            s=0
            for p in set(itertools.permutations(d)):
                for sg in itertools.product((1,-1),repeat=sum(1 for a in p if a)):
                    it=iter(sg); v=[a*next(it) if a else 0 for a in p]; z=1
                    for a,e in zip(y,coef(v)): z=z*pwv(a,e)%MP
                    s+=z
            memo[d]=s%MP
        return memo[d]
    return [sum(c*orb(d) for d,c in A[q].items())%MP for q in range(K+1)]
def refined(lam,N,E,sh,K,left=series,seed=1,limit=60):
    rng=random.Random(seed); ch,cur=currents(N,E,sh); D=sum(cur.values()); n=sum(lam)//2
    if D!=n*(2*n+1): return 'currents %d'%D,ch,cur
    if not ch: return 'no charges',ch,cur
    w=[rng.randrange(2,MP-1) for _ in ch]; W=[1]*len(N)
    for i,a in zip(ch,w): W[i]=a
    L=None; k=0
    for im in embed(n,cur):
        if L is None: L=left(N,E,sh,K,W); assert not any(L[1::2]); L=L[::2]
        if orbit(lam,im,w,K)==L: return 'ok',ch,cur
        k+=1
        if k>=limit: return 'charges differ (%d embeddings tried)'%k,ch,cur
    return ('wrong symmetry' if not k else 'charges differ'),ch,cur
