"""quotients.py [K]   Z2 quotients of the quivers whose Coulomb branch is a double cover of an orbit closure (search/cover_matches.txt, found by the searches of section 5).
Every Z2 symmetry that one can see in the quiver is tried, and H = (H_+ + H_-)/2 is compared with the closure through t^(2K) (default 4), with the double cover at the same time:
  exchange     of equal parts of the quiver: both have the same fluxes and count once, with the Casimir invariants at t^(4d) instead of t^(2d)
  reflections  of SO(2r) nodes, alone (O(2r) instead of SO(2r)) or of several nodes at once: one flux of the node is 0 and the Pfaffian is odd.  The half-hypermultiplets with eigenvalue -1 have zero modes,
               and they give the sign (-1)^(sum of |fluxes|) of every Sp neighbour
  signs        (-1)^(sum of fluxes) of U(r) and SO(2r) nodes, i^(flux) for SO(2), the parity (-1)^(sum of |fluxes|) of an Sp node with a box, and a phase for the second lattice copy
If the closure is the Coulomb branch of a quiver with O(2r) nodes, then the same quiver with SO(2r) nodes gives the closure or a cover of it, so it is in the list."""
import sys,os,itertools
from collections import Counter
import charges as C
from quivers import nodes,edges
from evaluate import values,cover,COV
from orbit_characters import F
MP=C.MP=998244353; I=pow(3,(MP-1)//4,MP); AB=C.AB; REV=C.REV                       # I: a square root of -1 modulo MP
HERE=os.path.dirname(os.path.abspath(__file__))
def closure(name,K):
    for l in open(HERE+'/orbit_series.txt'):
        if l.startswith('sp('): on='sp%s_%s'%(l[3],l.split()[1][1:-1].replace(',','.'))==name
        elif l.split()[:1]==['H:'] and on: return [int(x) for x in l.split()[1:2+K]]
def dress(T,r,x,w,M,k,R):
    """Casimir invariants of the unbroken group; w^(2 x sum of fluxes); k identical nodes; R: with the reflection"""
    c=Counter(x if C.isU(T) else map(abs,x)); d=[0]*(M+1); S=sum(x)
    if R and all(x): return d
    d[0]=(C.pwv(w,S)+C.pwv(w,S-2*min(x)))%MP if T=='d' and all(x) else C.pwv(w,S)
    def mul(g,s=1):
        g*=2*k
        for i in range(g,M+1): d[i]=(d[i]+s*d[i-g])%MP
    for v,q in c.items():
        if C.isU(T) or v:
            for j in range(1,q+1): mul(j)
        elif T=='d':
            for j in range(1,q): mul(2*j)
            mul(q,-1 if R else 1)
        else:
            for j in range(1,q+1): mul(2*j)
    return d
def twisted(N,E,sh,K,w,k,ek,R,own):
    """series of every lattice copy, for the quotient quiver: k[i] identical nodes, ek[e] identical edges, own[i]: kind of the edge between the two exchanged nodes i"""
    n=len(N); M=2*K; nb=C.nbrs(n,E); sc=C.scales(N,E); mx=max(sc); L=C.cutnode(N,E); mult={(i,j):m for (i,j,_),m in zip(E,ek)}; mult.update({(j,i):m for (i,j),m in list(mult.items())})
    parts=[list(range(n))] if L is None else C.comps(N,E,L); res_=[]
    def collect(items,out,lo):
        for h,u in items:
            h-=lo
            if h>2*M: continue
            assert h%2==0; h//=2
            for g in range(M+1-h): out[g+h]=(out[g+h]+u[g])%MP
    conv=lambda a,b: [sum(a[i]*b[g-i] for i in range(g+1))%MP for g in range(M+1)]
    for s in sh:
        P=[]; D=[]
        for i,(T,r,f) in enumerate(N):
            S=[(x,dress(T,r,x,w[i],M,k[i],R[i])) for x in C.points(T,r,int(2*K*mx/sc[i]+1e-9),s[i])]; S=[(x,d) for x,d in S if any(d)]
            P.append([x for x,_ in S]); D.append([(k[i]*C.vec(T,r,f,x)+(C.edge(N[i],N[i],own[i],x,x) if own[i] else 0),d) for x,d in S])
        tot=[0]*(M+1)
        for q,(vq,dq) in (zip(P[L],D[L]) if L is not None else [(None,(0,[1]+[0]*M))]):
            base,cur=vq,dq
            for c in parts:
                def rec(i,p):
                    ch=[(t,j,rec(j,i)) for t,j in nb[i] if j not in (p,L)]; pot=[t for t,j in nb[i] if j==L]; out=[]
                    for x,(v,d) in zip(P[i],D[i]):
                        v+=sum(mult[i,L]*C.edge(N[i],N[L],t,x,q) for t in pot)
                        for t,j,Q in ch:
                            if not Q: d=[0]*(M+1); break
                            e=[b+mult[i,j]*C.edge(N[i],N[j],t,x,y) for y,(b,_) in zip(P[j],Q)]; lo=min(e); S=[0]*(M+1); collect(zip(e,(u for _,u in Q)),S,lo); v+=lo; d=conv(d,S)
                        out.append((v,d))
                    return out
                T=rec(c[0],-1); S=[0]*(M+1)
                if not T: cur=S; break
                lo=min(b for b,_ in T); collect(T,S,lo); base+=lo; cur=conv(cur,S)
            if any(cur): assert base>=0 and base%2==0; collect([(base,cur)],tot,0)
        res_.append(tot)
    return res_
def automorphisms(N,E,sh):
    n=len(N); ad={}
    for i,j,s in E: ad[i,j]=s; ad[j,i]=REV[s]
    col=[(N[i],tuple(x[i] for x in sh)) for i in range(n)]
    def rec(p):
        i=len(p)
        if i==n:
            if all(p[p[a]]==a for a in range(n)): yield tuple(p)
            return
        for j in range(n):
            if j not in p and col[j]==col[i] and all(ad.get((i,a))==ad.get((j,p[a])) for a in range(i)): yield from rec(p+[j])
    return list(rec([]))
def divide(N,E,sh,p):
    """the quiver with every pair of exchanged nodes joined"""
    rep=[i for i in range(len(N)) if i<=p[i]]; ix={i:a for a,i in enumerate(rep)}; ix.update({p[i]:ix[i] for i in rep}); own=[None]*len(rep); m=Counter()
    for i,j,s in E:
        a,b=ix[i],ix[j]
        if a==b: assert s in '-='; own[a]=s
        else: m[(a,b,s) if a<b else (b,a,REV[s])]+=1
    return [N[i] for i in rep],list(m),[tuple(x[i] for i in rep) for x in sh],[1 if p[i]==i else 2 for i in rep],list(m.values()),own
ROOT8=pow(3,(MP-1)//8,MP)                                                      # w is the square root of the fugacity: i^(flux) needs an eighth root of 1
def symmetries(N,E,sh):
    """(p,k,R,z): exchange p of nodes; for the nodes of divide(): number k of identical nodes, reflection R, power z of the sign"""
    for p in automorphisms(N,E,sh):
        n,e,s,k,m,own=divide(N,E,sh,p); C.cutnode(n,e)
        for R in itertools.product(*[(0,1) if x[0]=='d' else (0,) for x in n]):
            for z in itertools.product(*[range(4) if x[:2]==('d',1) else (0,1) if x[0] in 'du' or x[2] else (0,) for x in n]): yield p,k,R,z
def trace(N,E,sh,d,K):
    p,k,R,z=d; n,e,s,k,m,own=divide(N,E,sh,p); odd=[0]*len(n)
    for i,j,t in e:                                                            # a reflected node that is not exchanged acts on both exchanged neighbours
        for v,u in ((i,j),(j,i)):
            if R[v]: odd[u]+=AB[t][2]*(1 if k[v]==2 else k[u])
    w=[(I if o%2 else 1)*pow(ROOT8 if x[:2]==('d',1) else I,y,MP)%MP for o,x,y in zip(odd,n,z)]; return [L[::2] for L in twisted(n,e,s,K,w,k,m,R,own)]
sg=lambda x: x if x<=MP//2 else x-MP
if __name__=='__main__':
    K=int(sys.argv[1]) if len(sys.argv)>1 else 4; none=[]
    for l in open(HERE+'/search/cover_matches.txt'):
        t,a,b,c=[x.strip() for x in l.split('|')]; N,E,sh=nodes(a),edges(b),[tuple(map(int,x)) for x in c.split()]; name=t.split('~')[0]; tested=0; good={}
        exact=values(N,E,sh)==cover(t); goal=closure(name,K); full=COV[t]['series'][::2]; minus=[2*g-f for g,f in zip(goal,full)]            # H_- must be 2 H - H_+
        same=lambda L,ph: all(sum(p*x[g] for p,x in zip(ph,L))%MP==minus[g]%MP for g in range(len(L[0])))
        for d in symmetries(N,E,sh):
            L=trace(N,E,sh,d,2)
            for ph in itertools.product((1,),(1,MP-1,I,MP-I) if len(sh)==2 and any(L[1]) else (1,)):
                tested+=1; kind='exchange' if 2 in d[1] else 'reflection' if any(d[2]) else 'signs'
                if same(L,ph) and (kind not in good or sum(d[3])<sum(good[kind][0][3])) and same(trace(N,E,sh,d,K),ph): good[kind]=(d,ph)
        print('%-22s %-45s %s   double cover: %s, %d symmetries'%(t,a,b,exact,tested),flush=True)
        for kind,((p,k,R,z),ph) in good.items():
            r=[i for i in range(len(N)) if i<=p[i]]; w=[]
            if 2 in k: w.append('exchange of '+' and '.join('%d,%d'%(i,j) for i,j in enumerate(p) if i<j))
            if any(R): w.append('reflection of '+' and '.join(str(r[i]) for i,x in enumerate(R) if x))
            if any(z): w.append('signs of '+' and '.join(str(r[i]) for i,x in enumerate(z) if x))
            if len(sh)==2 and ph[-1]!=1: w.append('phase of the second copy')
            print('     closure through t^%d: %s'%(2*K,', '.join(w)))
        if not good: none.append(t); print('     no quotient gives the closure')
    print(len(none),'quivers without such a quotient:',' '.join(sorted(set(none))))
