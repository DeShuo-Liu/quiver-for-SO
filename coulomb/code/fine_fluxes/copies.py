"""The monopole formula for one lattice copy with any rational fluxes, to all orders in t, and the group of all allowed copies of a tree quiver.

  nodes  (T,r,f)  T = 'd' SO(2r), 'b' SO(2r+1), 'c' Sp(r), 'u' U(r), 'a' U(r) with an adjoint;  f = half-hypers in the box (flavours for u and a)
  edges  (i,j,k)  k = '-' ordinary, '=' counted twice, '>' double and '>>' triple with i long, '<' and '<<' the same with j long
  copy   x = (x_1,...,x_n), one class in Q/Z for each node: the fluxes of node i lie in x_i + Z.  For a real group x_i = 0 or 1/2 and the fluxes are +-m.

Method of Copy: rescale the fluxes so that every edge is ordinary and every flux an integer.  2 Delta is then a sum over the levels l = 1,2,3,... of a
function E(k_l) of the numbers of fluxes that reach level l, so the sum over all fluxes is a periodic chain of steps between finitely many states.
Written independently of so8_all.py, which has this method for integer and half-odd fluxes; brute() is a direct sum for tests (python3 copies.py)."""
import sys,itertools
from fractions import Fraction as F
from math import gcd,lcm
from functools import reduce
from collections import Counter
MU={'-':(1,1),'=':(1,1),'>':(2,1),'<':(1,2),'>>':(3,1),'<<':(1,3)}; SHORT={'d':0,'b':2,'c':4,'u':0,'a':0}
# ---------- all allowed copies
def conditions(nodes,edges,box={}):
    """integer rows A: x is allowed if A x is an integer vector.  box: {node: 2 or 3} for a box that is a flavour at the end of a double or triple edge"""
    n=len(nodes); A=[]
    def add(*t):
        v=[0]*n
        for i,c in t: v[i]=c
        A.append(v)
    for i,(T,r,f) in enumerate(nodes):
        if T=='b': add((i,1))                                                 # root e_i
        if T=='c' or (T=='d' and r>1): add((i,2))                             # root 2e_i, or the sum of e_i+e_j and e_i-e_j
        if f: add((i,box.get(i,1)))
    for i,j,k in edges:
        a,b=MU[k]; Ti,Tj=nodes[i][0],nodes[j][0]
        for s in ((-1,) if Ti in 'ua' and Tj in 'ua' else (1,-1)): add((i,a),(j,s*b))
        if Ti=='b': add((j,b))                                                # zero weight of the vector of SO(2r+1)
        if Tj=='b': add((i,a))
    return A
def smith(A):
    """diagonal D and unimodular V with U A V = D"""
    A=[r[:] for r in A]; m,n=len(A),len(A[0]); V=[[int(i==j) for j in range(n)] for i in range(n)]; t=0; D=[]
    while t<n:
        piv=[(abs(A[i][j]),i,j) for i in range(t,m) for j in range(t,n) if A[i][j]]
        if not piv: break
        _,i,j=min(piv); A[t],A[i]=A[i],A[t]
        for M in (A,V):
            for r in M: r[t],r[j]=r[j],r[t]
        p=A[t][t]; done=True
        for i in range(t+1,m): q=A[i][t]//p; A[i]=[x-q*y for x,y in zip(A[i],A[t])]; done&=A[i][t]==0
        for j in range(t+1,n):
            q=A[t][j]//p
            for M in (A,V):
                for r in M: r[j]-=q*r[t]
            done&=A[t][j]==0
        if done:
            bad=[i for i in range(t+1,m) if any(x%p for x in A[i][t+1:])]
            if bad: A[t]=[x+y for x,y in zip(A[t],A[bad[0]])]; continue
            D.append(abs(p)); t+=1
    return D,V
def allowed(nodes,edges,box={}):
    """all allowed copies, sorted; None if there are infinitely many (an overall U(1) acts trivially)"""
    A=conditions(nodes,edges,box); n=len(nodes); D,V=smith(A)
    if len(D)<n: return None
    out={tuple(sum(V[i][j]*F(k[j],D[j]) for j in range(n))%1 for i in range(n)) for k in itertools.product(*[range(d) for d in D])}
    assert all(sum(a*b for a,b in zip(r,x)).denominator==1 for r in A for x in out); return sorted(out)
# ---------- one copy to all orders
class Copy:
    def __init__(self,nodes,edges,x):
        n=len(nodes); s={0:F(1)}; todo=list(edges)
        while todo:
            for e in todo:
                i,j,k=e; a,b=MU[k]                                            # |a m_i +- b m_j|: scales s_i/s_j = a/b
                if i in s: s[j]=s[i]*b/a
                elif j in s: s[i]=s[j]*a/b
                else: continue
                todo.remove(e); break
        g=reduce(lambda p,q:F(gcd(p.numerator*q.denominator,q.numerator*p.denominator),p.denominator*q.denominator),s.values())
        s=[int(s[i]/g) for i in range(n)]; c=reduce(lcm,[(s[i]*F(x[i])).denominator for i in range(n)],1)
        self.nodes,self.edges,self.n=nodes,edges,n; self.p=[c*a for a in s]; self.q=[int(c*a*F(z))%(c*a) for a,z in zip(s,x)]    # fluxes in p Z + q
        self.S=reduce(lcm,s)*c; self.X=2*self.S; self.sg=[T in 'ua' for T,_,_ in nodes]        # sg: positive and negative fluxes step separately
        assert all(T in 'ua' or (2*q)%p==0 for (T,r,f),p,q in zip(nodes,self.p,self.q))
        ax=[[(a,b) for a in range(r+1) for b in range(r+1-a)] if T in 'ua' else [(a,0) for a in range(r+1)] for T,r,f in nodes]
        self.states=sorted(itertools.product(*ax),key=lambda k:sum(map(sum,k))); self.E={k:self.level(k) for k in self.states}
        assert all(v>0 for k,v in self.E.items() if any(map(sum,k))),'not a good quiver'
        self.per=reduce(lcm,self.p); g=reduce(gcd,list(self.E.values())+[self.X]); self.E={k:v//g for k,v in self.E.items()}; self.X//=g
    def level(self,k):
        """2 Delta (times S) of one level: the exponent of the vector of unit fluxes 1,...,1,0,...,0,-1,...,-1 at every node"""
        L=[[1]*a+[-1]*b+[0]*(r-a-b) for (T,r,f),(a,b) in zip(self.nodes,k)]; e=0
        for (T,r,f),m,p in zip(self.nodes,L,self.p):
            v=(f-SHORT[T])*sum(map(abs,m))
            if T!='a': v-=sum(2*abs(m[i]-m[j])+(0 if T=='u' else 2*abs(m[i]+m[j])) for i in range(r) for j in range(i+1,r))
            assert v*self.S%p==0; e+=v*self.S//p
        for i,j,kd in self.edges:
            a,b=MU[kd]; w=F(self.p[i],a); assert w==F(self.p[j],b); v=edge(self.nodes[i][0],L[i],self.nodes[j][0],L[j],1,1)*(2 if kd=='=' else 1)*self.S/w
            assert v.denominator==1; e+=int(v)
        return e
    def bound(self):
        """degree in t^2 of a common denominator of the series: longest chains of states with the same E, and the Casimir factors"""
        d=0
        for v in set(self.E.values())-{0}:
            best={}
            for k in self.states:
                lo=[k[:i]+(t,)+k[i+1:] for i,(a,b) in enumerate(k) for t in ((a-1,b),(a,b-1)) if min(t)>=0]
                best[k]=max([best[j] for j in lo],default=0)+(self.E[k]==v)
            d+=v*self.per*max(best.values())
        for T,r,f in self.nodes: d+=self.X*sum(range(1,r+1) if T in 'ua' else range(2,2*r+1,2))
        return -(-d//self.X)
    def series(self,K):
        """coefficients of t^0, t^2, ..., t^(2K); None if some power of t is not an even integer"""
        from flint import fmpz_series,ctx
        X,per,n=self.X,self.per,self.n; M=X*K; ctx.cap=M+1; one=fmpz_series([1],M+1); nil=fmpz_series([0],M+1)
        geo=lambda q:fmpz_series([1 if i%q==0 else 0 for i in range(M+1)],M+1); mon=lambda e:fmpz_series([0]*e+[1],M+1) if e<=M else nil
        gl=[one]; ev=[one]                                                    # Casimir factors of U(q) and Sp(q)
        for q in range(1,max(r for _,r,_ in self.nodes)+1): gl.append(gl[-1]*geo(X*q)); ev.append(ev[-1]*geo(2*X*q))
        up=[[l%p==q%p for p,q in zip(self.p,self.q)] for l in range(per)]; dn=[[l%p==(-q)%p for p,q in zip(self.p,self.q)] for l in range(per)]
        W=[{} for _ in range(per)]                                            # W[l][k]: everything at levels >= l if level l has state k (l modulo per)
        P=[[{} for _ in range(n+1)] for _ in range(per)]                      # the same if first the nodes 0..i-1 may step down
        geoE={}
        for k in self.states:
            step=[]
            for l in range(per):
                acc=nil; parts=[]
                for i,(a,b) in enumerate(k):
                    for y in range(a+1 if up[l][i] or (not self.sg[i] and dn[l][i]) else 1):
                        for z in range(b+1 if dn[l][i] else 1):
                            if y or z: acc=acc+gl[y]*gl[z]*P[(l+1)%per][i][k[:i]+((a-y,b-z),)+k[i+1:]]
                    parts.append(acc)
                step.append((acc,parts))
            e=self.E[k]
            for l in range(per):
                if not e: w=one
                else:
                    w=nil
                    for j in range(per):
                        if e*(j+1)<=M: w=w+step[(l+j)%per][0]*mon(e*(j+1))
                    if e not in geoE: geoE[e]=geo(e*per)
                    w=w*geoE[e]
                W[l][k]=P[l][0][k]=w
            for l in range(per):
                for i in range(n): P[l][i+1][k]=W[l][k]+step[(l-1)%per][1][i]
        H=nil
        for k in self.states:
            w=W[1%per][k]
            for i,((T,r,f),(a,b)) in enumerate(zip(self.nodes,k)):
                z=r-a-b
                if z and self.q[i]%self.p[i]: w=None; break                   # a zero flux needs an integer class
                w=w*(gl[z] if T in 'ua' else ev[z] if T in 'bc' else ev[z-1]*geo(X*z) if z else fmpz_series([2],M+1))
            if w is not None: H=H+w
        v=[int(y) for y in (list(H)+[0]*(M+1))[:M+1]]
        return None if any(y for i,y in enumerate(v) if i%X) else v[::X]
# ---------- direct sum
def edge(Ti,m,Tj,q,a,b):
    if Ti in 'ua' and Tj in 'ua': return F(sum(abs(a*y-b*z) for y in m for z in q))
    wt=lambda T,v,c:[c*s*y for y in v for s in (1,-1)]+([0] if T=='b' else []); return F(sum(abs(y+z) for y in wt(Ti,m,a) for z in wt(Tj,q,b)),2)
def brute(nodes,edges,x,K,B):
    """coefficients of t^0, t^2, ..., t^(2K) from the fluxes with |m| <= B[i] at node i, in the Weyl chamber; None as in series"""
    def chamber(T,r,z,B):
        v=[y for y in sorted((z+n for n in range(-B-1,B+1)),reverse=True) if abs(y)<=B and (T in 'ua' or y>=0)]
        o=list(itertools.combinations_with_replacement(v,r)); return o+[c[:-1]+(-c[-1],) for c in o if T=='d' and c[-1]>0]
    def casimirs(T,m):
        d=[]
        for v,k in Counter(m if T in 'ua' else [abs(y) for y in m]).items():
            d+=range(1,k+1) if v or T in 'ua' else [2*i for i in range(1,k)]+[k] if T=='d' else [2*i for i in range(1,k+1)]
        return d
    H=[0]*(K+1)
    for fl in itertools.product(*[chamber(T,r,F(z),b) for (T,r,f),z,b in zip(nodes,x,B)]):
        e=F(0)
        for (T,r,f),m in zip(nodes,fl):
            e+=(f-SHORT[T])*sum(map(abs,m))
            if T!='a': e-=sum(2*abs(m[i]-m[j])+(0 if T=='u' else 2*abs(m[i]+m[j])) for i in range(r) for j in range(i+1,r))
        for i,j,k in edges: e+=edge(nodes[i][0],fl[i],nodes[j][0],fl[j],*MU[k])*(2 if k=='=' else 1)
        if e%2: return None
        e=int(e)//2
        if e<=K:
            c=[1]+[0]*(K-e)
            for (T,r,f),m in zip(nodes,fl):
                for q in casimirs(T,m):
                    for i in range(q,K-e+1): c[i]+=c[i-q]
            for i,v in enumerate(c): H[e+i]+=v
    return H
if __name__=='__main__':
    u=lambda r,f=0:('u',r,f); c=lambda r,f=0:('c',r,f); d=lambda r,f=0:('d',r,f); a=lambda r,f=0:('a',r,f); b=lambda r,f=0:('b',r,f); bad=0
    for name,q,e,box,K,B in (('U(3) =3> U(2)[1]',[u(3),u(2,1)],'0>>1',{},3,(3,9)),
        ('U(1) - U(2)[2] <3= U(1)',[u(2,2),u(1),u(1)],'0-1 0<<2',{0:2},3,(4,4,4)),
        ('U(1)[12] = U(1) <= U(2)+adj',[u(1),u(1,12),a(2)],'0=1 0<2',{1:3},3,(6,3,3)),
        ('U(1) =3> Sp(1)[2] - Sp(1)[2] <3= U(1)',[c(1,2),u(1),c(1,2),u(1)],'0<<1 0-2 2<<3',{0:2,2:2},3,(6,4,6,4)),
        ('U(1) = U(1) =3> Sp(1)[2] => U(1)',[u(1),u(1),c(1,2),u(1)],'0=1 0>>2 2>3',{2:2},3,(3,3,6,9)),
        ('U(1) =3> Sp(1) <= SO(4)[2]',[c(1),u(1),d(2,2)],'0<<1 0<2',{2:2},2,(6,3,4)),
        ('U(1) =3> Sp(1)[2] => SO(3)[2]',[c(1,2),u(1),b(1,2)],'0<<1 0>2',{0:2},3,(6,4,8))):
        e=[(int(w[0]),int(w[-1]),w[1:-1]) for w in e.split()]
        for x in allowed(q,e,box):
            s,z=Copy(q,e,x).series(K),brute(q,e,x,K,B); ok=s==z; bad+=not ok
            print('%-40s copy (%s)  %s  %s'%(name,', '.join(map(str,x)),s,'direct sum agrees' if ok else 'DIRECT SUM DIFFERS: %s'%z),flush=True)
    sys.exit(bad)
