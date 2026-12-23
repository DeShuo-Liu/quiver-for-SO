"""All orders in t.  The Hilbert series of every quiver of the table is computed as an exact rational function and compared with that of the orbit.

Level sets.  Delta is a sum of terms |m_a +- q_b|, |m_a|, and these are additive when every flux is cut into unit steps:
    2 Delta(m) = sum over levels l = 1,2,3,...  of  E(k_l),    k_l[i] = number of fluxes of node i with |flux| >= l
(for U(r) the numbers of fluxes >= l and <= -l are kept separately).  The k_l decrease with l, and the dressing factors depend only on the steps k_l - k_(l+1).
So W(k) = sum over everything beyond a level with state k solves  W(k) = u^E(k) sum_{k'<=k} B(k-k') W(k'),  a triangular system:
finitely many states, one geometric series for each.  Long nodes and half-odd fluxes step only at some levels, which gives a periodic version of the same system.

Degree bound.  Each term of the sum is a product of u^(cE)/(1-u^(pE)), 0<c<=p, over a strictly decreasing chain of states, times a dressing factor,
so H is a rational function of degree <= 0 with the denominator  prod over nodes and degrees (1-x^d) * prod_v (1-u^(pv))^(R_v),
R_v = largest number of states with E=v in a chain.  The orbit has N(x)/(1-x)^(2D).  If two such functions agree as power series up to
the degree of the common denominator, they are equal.  The program computes to that order with exact integers.   Needs python-flint."""
import sys,itertools,time
from math import comb,gcd
from functools import reduce
from flint import fmpz_series,ctx,fmpz_poly
from so9_all import TABLE,show,o,dimorb,hseries
def setup(nodes,edges,shift):
    n=len(nodes); s=[1]*n
    for i in range(1,n): s[i]={'-':s[i-1],'>':s[i-1]/2,'<':s[i-1]*2}[edges[i-1]]
    m=min(s); s=[int(v/m) for v in s]                                    # scaled fluxes L_i = 2 s_i m_i: ordinary edges everywhere
    step=[(2*a,a*z) for a,z in zip(s,shift)]                              # L_i in  (period) Z + (offset)
    return s,step
def energy(nodes,edges,s,k):
    """4 * (2 Delta) for one level of the scaled fluxes, i.e. 8 Delta"""
    e=0; occ=[(a if isinstance(a,int) else sum(a)) for a in k]
    for (T,r,f),a,q,c in zip(nodes,k,occ,s):
        if T=='u': v=-sum(p*(r-p) for p in a)*2
        else: v=-4*(comb(r,2)-comb(r-q,2))-{'d':0,'b':2,'c':4}[T]*q
        v+=f*q; assert 2*v%c==0; e+=2*v//c
    for i in range(len(nodes)-1):
        (T,r,_),(U,p,_)=nodes[i],nodes[i+1]; c=min(s[i],s[i+1]); c=s[i+1] if edges[i]=='>' else s[i]
        if T=='u' and U=='u': v=sum(a*(p-b)+(r-a)*b for a,b in zip(k[i],k[i+1]))
        else:
            v=2*(r*p-(r-occ[i])*(p-occ[i+1]))
            if T=='b': v+=occ[i+1]
            if U=='b': v+=occ[i]
        assert 2*v%c==0; e+=2*v//c
    return e
def states(nodes):
    ax=[]
    for T,r,f in nodes: ax.append([(p,q) for p in range(r+1) for q in range(r+1-p)] if T=='u' else list(range(r+1)))
    S=list(itertools.product(*ax)); w=lambda k:sum(a if isinstance(a,int) else sum(a) for a in k); S.sort(key=w); return S
def solve(nodes,edges,shift,minus=(),M=None,info=None):
    """one lattice copy as a power series in u; returns (series, order of x in u, bound on the degree of the denominator)"""
    s,step=setup(nodes,edges,shift); S=states(nodes); E={k:energy(nodes,edges,s,k) for k in S}
    per=reduce(lambda a,b:a*b//gcd(a,b),[p for p,_ in step]); assert all(E[k]>0 for k in S[1:]),'not a good quiver'
    # common factor of the levels, then of the exponents
    g=reduce(gcd,[p for p,_ in step]+[c for _,c in step]); step=[(p//g,c//g) for p,c in step]; per//=g; E={k:v*g for k,v in E.items()}
    h=reduce(gcd,E.values(),8); E={k:v//h for k,v in E.items()}; X=8//h
    hop=[[(l-c)%p==0 for p,c in step] for l in range(per)]                # may node i end at a level l = residue mod per?
    # bound
    vals=sorted(set(E.values())-{0}); den=0
    low=lambda k:[k[:i]+((a-1,) if isinstance(a,int) else (t,))+k[i+1:] for i,a in enumerate(k) for t in ([None] if isinstance(a,int) else [(a[0]-1,a[1]),(a[0],a[1]-1)]) if (a>0 if isinstance(a,int) else min(t)>=0)]
    if info is not None or M is None:
        for v in vals:                                                    # longest chain through states with E=v: dynamic programming over all states below
            best={}
            for k in S: best[k]=max([best[j] for j in low(k)],default=0)+(E[k]==v)
            den+=v*per*max(best.values())
        for T,r,f in nodes: den+=X*sum({'d':[2*d for d in range(1,r+1)],'b':[2*d for d in range(1,r+1)],'c':[2*d for d in range(1,r+1)],'u':range(1,r+1)}[T])
    if M is None: return den,X
    ctx.cap=M+1
    geo=lambda d:fmpz_series([1 if i%d==0 else 0 for i in range(M+1)],M+1)
    fac=[fmpz_series([1],M+1)]
    rmax=max(r for _,r,_ in nodes)
    for d in range(1,rmax+1): fac.append(fac[-1]*geo(X*d))                # U(j) factors
    evn=[fmpz_series([1],M+1)]
    for d in range(1,rmax+1): evn.append(evn[-1]*geo(2*X*d))              # Sp(j) factors
    def zero(T,z,neg):
        if T=='u': return fac[z]
        if T in 'bc': return evn[z]
        if z==0: return None if neg else fmpz_series([2],M+1)
        if neg: return evn[z]*fmpz_series([1]+[0]*(X*z-1)+[-1],M+1)       # 1/(1+x^z) instead of 1/(1-x^z)
        return evn[z-1]*geo(X*z)
    def shift_(a,e): return a*fmpz_series([0]*e+[1],M+1) if e<=M else fmpz_series([0],M+1)
    W=[{} for _ in range(per)]; Tn=[[{} for _ in range(len(nodes)+1)] for _ in range(per)]; O=fmpz_series([0],M+1)
    for k in S:
        R=[]
        for l in range(per):                                             # level l: node i may step down if hop[l][i]; T_i = sums over the first i nodes
            part=[]; tot=O; nx=(l+1)%per
            for i,(T,r,f) in enumerate(nodes):
                if hop[l][i]:
                    a=k[i]
                    if isinstance(a,int): L=[(fac[j],k[:i]+(a-j,)+k[i+1:]) for j in range(1,a+1)]
                    else: L=[(fac[x]*fac[y],k[:i]+((a[0]-x,a[1]-y),)+k[i+1:]) for x in range(a[0]+1) for y in range(a[1]+1) if x or y]
                    for b,j in L: tot=tot+b*Tn[l][i][j]
                part.append(tot)
            R.append((tot,part))
        e=E[k]
        for l in range(per):
            if e==0: w=fmpz_series([1],M+1)
            else:
                w=O
                for j in range(per): w=w+shift_(R[(l+j)%per][0],e*(j+1))
                w=w*geo(e*per)
            W[l][k]=w
        for l in range(per):                                             # partial sums that include the state itself, one level further
            Tn[l][0][k]=W[(l+1)%per][k]
            for i in range(len(nodes)): Tn[l][i+1][k]=W[(l+1)%per][k]+R[l][1][i]
    H=O
    for k in S:
        f_=W[1%per][k]; good=True
        for i,((T,r,_),a,(p,c)) in enumerate(zip(nodes,k,step)):
            z=r-(a if isinstance(a,int) else sum(a))
            if z and c%p: good=False; break
            q=zero(T,z,i in minus)
            if q is None: good=False; break
            f_=f_*q
        if good: H=H+f_
    if info is not None: info.update(E=E,X=X,states=S)
    return H,X,den
def hilb(nodes,edges,shifts=None,common=(),M=None):
    """list of coefficients of x^0..x^M"""
    n=len(nodes); shifts=shifts or [(0,)*n]; tot=None
    for sh in shifts:
        for mn in [()]+([tuple(common)] if common else []):
            den,X=solve(nodes,edges,sh); top=X*M
            h,X,_=solve(nodes,edges,sh,mn,top); c=[int(v) for v in (list(h)+[0]*(top+1))[:top+1]]
            assert not any(v for i,v in enumerate(c) if i%X)
            c=c[::X]; tot=c if tot is None else [a+b for a,b in zip(tot,c)]
    if common: assert all(v%2==0 for v in tot); tot=[v//2 for v in tot]
    return tot
def bound(nodes,edges,shifts=None):
    n=len(nodes); return max(-(-a//b) for a,b in [solve(nodes,edges,sh) for sh in (shifts or [(0,)*n])])
def numerator(h,D,K): return [sum((-1)**i*comb(2*D,i)*h[k-i] for i in range(min(k,2*D)+1)) for k in range(K+1)]
def orbit(lam):
    D=dimorb('so',lam)//2; n=numerator(list(hseries('so',lam,D+1)),D,D+1); assert n[D+1]==0 and n[:D+1]==n[:D+1][::-1]; return D,n[:D+1]
if __name__=='__main__':
    pick=[int(i) for i in sys.argv[1].split(',')] if len(sys.argv)>1 else range(len(TABLE)); N={}
    for i in pick:
        lam,q,e,opt=TABLE[i]; e=e or o(q); t=time.time()
        if lam not in N: N[lam]=orbit(lam)
        D,n=N[lam]
        # the common denominator of all lattice copies is at most the product; 2D more for the orbit
        M=sum(-(-a//b) for a,b in [solve(q,e,sh) for sh in opt.get('shifts',[(0,)*len(q)])])*(2 if opt.get('common') else 1)+2*D
        h=hilb(q,e,opt.get('shifts'),opt.get('common',()),M)
        num=numerator(h,D,M); ok=num[:D+1]==n and not any(num[D+1:])
        print('%-22s %-72s %s  (order needed t^%d, computed to t^%d, %.0fs)'%(lam,show(q,e),'EQUAL to all orders' if ok else 'DIFFERS %s'%num[:8],2*M,2*M,time.time()-t),flush=True)
