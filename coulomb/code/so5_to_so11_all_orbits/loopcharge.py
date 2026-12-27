"""Charge check for quivers with one closed loop of ordinary and '=' edges that has an SO(2) or U(1) node on the loop: its flux is fixed, the rest is a tree."""
import sys,itertools,random
import paths
from collections import Counter
from refine import embed,orbit_series,MP,pwv,charged
from cls import nbrs
def points(T,r,s,cut):
    v=[x for x in range(-cut,cut+1) if x%2==s]; U=T in 'ua'
    if not U: v=[x for x in v if x>=0]
    return list(itertools.combinations_with_replacement(sorted(v,reverse=True),r))
def V2(T,r,f,x):            # 2*(2 Delta) of vector and box, fluxes doubled
    U=T in 'ua'; V=0
    for a in range(r):
        for b in range(a+1,r): V-=2*(abs(x[a]-x[b])+(0 if U else abs(x[a]+x[b])))
    F=sum(map(abs,x)); V-={'c':4,'b':2}.get(T,0)*F
    return (0 if T=='a' else V)+f*F
def edge2(A,B,k,x,y):
    uu=A[0] in 'ua' and B[0] in 'ua'; v=0
    for p in x:
        for r in y: v+=abs(p-r) if uu else abs(p+r)+abs(p-r)
    if A[0]=='b': v+=sum(map(abs,y))
    if B[0]=='b': v+=sum(map(abs,x))
    return v*(2 if k=='=' else 1)
def dress(T,r,x,w,M):       # polynomial in t (index = power of t) of the dressing factor times the charge
    U=T in 'ua'; c=Counter(x if U else map(abs,x)); d=[0]*(M+1); S=sum(x)
    if U: d[0]=pwv(w,S)
    elif T=='d' and all(x): d[0]=(pwv(w,S)+pwv(w,-S))%MP if r==1 else 2
    else: d[0]=1
    def mul(g):
        for i in range(2*g,M+1): d[i]=(d[i]+d[i-2*g])%MP
    for v,k in c.items():
        if U or v:
            for j in range(1,k+1): mul(j)
        elif T=='d':
            for j in range(1,k): mul(2*j)
            mul(k)
        else:
            for j in range(1,k+1): mul(2*j)
    return d
def ser(N,E,sh,K,w):
    n=len(N); M=2*K; nb=nbrs(n,E); assert all(s in '-=' for _,_,s in E); OFF=60*K
    # cut node: rank one abelian node whose removal leaves no loop
    def comps(L):
        seen={L}; out=[]
        for i in range(n):
            if i in seen: continue
            st=[i]; seen.add(i); c=[i]
            while st:
                a=st.pop()
                for s,j in nb[a]:
                    if j not in seen: seen.add(j); st.append(j); c.append(j)
            out.append(c)
        return out
    L=next(i for i in range(n) if N[i][1]==1 and N[i][0] in 'du' and all(sum(1 for a,b,_ in E if a in c and b in c)==len(c)-1 for c in comps(i)))
    C=comps(L); tot=[0]*(M+1); cut=2*K
    for s in sh:
        P=[points(N[i][0],N[i][1],s[i],cut) for i in range(n)]; D=[[(V2(*N[i],x),dress(N[i][0],N[i][1],x,w[i],M)) for x in P[i]] for i in range(n)]
        for q,(vq,dq) in zip(P[L],D[L]):
            res=dict({vq:list(dq)})
            for c in C:
                def rec(i,p):
                    out=[]
                    pot=[(s2,j) for s2,j in nb[i] if j==L]; ch=[(s2,j,rec(j,i)) for s2,j in nb[i] if j!=p and j!=L]
                    for x,(v,d) in zip(P[i],D[i]):
                        v=v+sum(edge2(N[i],N[L],s2,x,q) for s2,_ in pot); cur={v:list(d)}
                        for s2,j,Q in ch:
                            S={}
                            for y,R in zip(P[j],Q):
                                e=edge2(N[i],N[j],s2,x,y)
                                for a,z in R.items():
                                    t=S.setdefault(a+e,[0]*(M+1))
                                    for k in range(M+1): t[k]+=z[k]
                            m=min(S); cur2={}
                            for a,z in cur.items():
                                for b,u in S.items():
                                    if b-m>2*M: continue
                                    t=cur2.setdefault(a+m,[0]*(M+1)); h=(b-m); assert h%2==0; h//=2
                                    for k in range(M+1):
                                        if z[k]:
                                            for l in range(M+1-k-h): t[k+l+h]=(t[k+l+h]+z[k]*u[l])%MP
                            cur=cur2
                        out.append(cur)
                    return out
                T=rec(c[0],-1); new={}
                for R in T:
                    for a,z in R.items():
                        for b,u in res.items():
                            t=new.setdefault(a+b,[0]*(M+1))
                            for k in range(M+1):
                                if u[k]:
                                    for l in range(M+1-k): t[k+l]=(t[k+l]+u[k]*z[l])%MP
                res=new
            for a,z in res.items():
                assert a%2==0; h=a//2
                for k in range(M+1):
                    if z[k] and 0<=k+h<=M: tot[k+h]=(tot[k+h]+z[k])%MP
                    assert not (z[k] and k+h<0)
    return tot
def currents(N,E,sh):
    n=len(N); ch=[i for i in range(n) if charged(N[i])]; tot=Counter()
    for s in sh:
        P=[points(N[i][0],N[i][1],s[i],2) for i in range(n)]; V=[[V2(*N[i],x) for x in P[i]] for i in range(n)]; idx=[range(len(p)) for p in P]
        EE=[{(a,b):edge2(N[i],N[j],k,P[i][a],P[j][b]) for a in idx[i] for b in idx[j]} for i,j,k in E]
        for z in itertools.product(*idx):
            if sum(V[i][a] for i,a in enumerate(z))+sum(M[z[i],z[j]] for M,(i,j,_) in zip(EE,E))==4:
                J=[[0]*len(ch)]; mult=1
                for i,a in enumerate(z):
                    x=P[i][a]; T=N[i][0]
                    if i in ch:
                        k=ch.index(i); v=sum(x)
                        J=[j[:k]+[v]+j[k+1:] for j in J]+([j[:k]+[-v]+j[k+1:] for j in J] if T=='d' and v else [])
                    elif T=='d' and all(x): mult*=2
                for j in J: tot[tuple(j)]+=mult
    tot[(0,)*len(ch)]+=len(ch); return ch,tot
def check(lam,N,E,sh,K,seed=1):
    ch,cur=currents(N,E,sh); rng=random.Random(seed); dim=sum(cur.values()); R=[]
    one=ser(N,E,sh,K,[1]*len(N)); w=[rng.randrange(2,MP-1) if charged(x) else 1 for x in N]; q=ser(N,E,sh,K,w)
    for im in itertools.islice(embed(sum(lam),cur),6):
        o=orbit_series(lam,im,[w[i] for i in ch],K,rng); 
        if o==q[::2]: return 'ok',dim,one[::2]
        R.append((o,q[::2]))
    return ('no embedding' if not R else 'differs'),dim,one[::2]
if __name__=='__main__':
    T={'d':'d','c':'c','u':'u','a':'a'}; import re,time
    for l in open(sys.argv[1]):
        if l[0]=='#': continue
        w,N,E,sh,_=[x.strip() for x in l.split('|')]; lam=tuple(int(x) for x in w.split('_')[1].split('.'))
        N=[(x[0],int(re.match(r'\d+',x[1:]).group()),int(x[x.index('[')+1:-1]) if '[' in x else 0) for x in N.split()]; E=[(int(a),int(b),s) for a,s,b in (re.match(r'(\d+)(\D+)(\d+)',x).groups() for x in E.split())]; sh=[tuple(map(int,s)) for s in sh.split(';')]
        t=time.time()
        try: r=check(lam,N,E,sh,int(sys.argv[2]))
        except StopIteration: r='no abelian cut node'
        print(w,' '.join('%s%d%s'%(a,b,'[%d]'%c if c else '') for a,b,c in N),' '.join('%d%s%d'%(a,s,b) for a,b,s in E),r,'%.0fs'%(time.time()-t),flush=True)
