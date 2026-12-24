"""Coulomb branch quivers for every nilpotent orbit closure of so(7): the table, and the monopole formula to all orders in t.

  H(t) = sum over fluxes t^(2 Delta) P(t;m)   for tree quivers.
  node  ('d',r,f): SO(2r)   ('b',r,f): SO(2r+1)   ('c',r,f): Sp(r)   ('u',r,f): U(r);   f = half-hypers in the vector/fundamental (for u: flavours)
  edge  (i,j,k):  k = '-' ordinary, '=' ordinary counted twice (a full hypermultiplet between two Sp nodes), '>' double with i long, '<' double with j long
  2 Delta = nodes  d: -2 sum|m_i+-m_j|, b: the same -2 sum|m_i|, c: the same -4 sum|m_i|, u: -2 sum|m_i-m_j|;  box f sum|m_i|;
            edges  1/2 sum_{w,w'} |a w(m)+b w'(q)|, (a,b)=(1,1),(2,1),(1,2);  u-u: sum|a m_i-b q_j|;  u-(d,b,c): sum over m_i and all weights w'
  shifts: the lattice copies that are summed; 1 at position i = fluxes of node i in Z+1/2.   common: SO(2r) nodes that share one reflection, S(O x O).

Level sets.  Delta is a sum of terms |m_a +- q_b|, |m_a|, and these are additive when every flux is cut into unit steps:
    2 Delta(m) = sum over levels l = 1,2,3,...  of  E(k_l),    k_l[i] = number of fluxes of node i with |flux| >= l
(for U(r) the numbers of fluxes >= l and <= -l are kept separately).  The k_l decrease with l, and the dressing factors depend only on the steps
k_l - k_(l+1).  So W(k) = sum over everything beyond a level with state k solves W(k) = u^E(k) sum_{k'<=k} B(k-k') W(k'), a triangular system with
finitely many states and one geometric series for each.  Long nodes and half-odd fluxes step only at some levels: a periodic version of the same system.
There is no cutoff on the fluxes.

All orders.  Each term is a product of u^(cE)/(1-u^(pE)), 0<c<=p, over a strictly decreasing chain of states, times a dressing factor, so H is a
rational function of degree <= 0 with denominator prod over nodes and degrees (1-x^d) * prod_v (1-u^(pv))^(R_v), R_v = largest number of states with
E=v in a chain.  The orbit has N(x)/(1-x)^(2D).  Two such functions that agree up to the degree of the common denominator are equal.
Needs python-flint."""
import sys,itertools,time
from math import comb,gcd
from functools import reduce
from flint import fmpz_series,ctx
from jm import hseries,dimorb
d=lambda r,f=0:('d',r,f); c=lambda r,f=0:('c',r,f); b=lambda r,f=0:('b',r,f); u=lambda r,f=0:('u',r,f); a=lambda r,f=0:('a',r,f)
def chain(q,e=None):
    e=e or '-'*(len(q)-1); return [(i,i+1,k) for i,k in enumerate(e)]
def tree(n,s):
    """edges from a string such as '0-1 0>2'"""
    out=[]
    for w in s.split():
        for k in '-=><':
            if k in w: i,j=w.split(k); out.append((int(i),int(j),k)); break
    assert len(out)==n-1; return out
T=[d(1),c(1),d(2)]
def row(lam,name,q,e=None,**opt): return (lam,name,q,chain(q,e) if e is None or not any(x.isdigit() for x in e) else tree(len(q),e),opt)
TABLE=[
 row((7,),'chain',T+[c(2),d(3,6)]),
 row((5,1,1),'chain',T+[c(2,1),b(2,4)]),
 row((5,1,1),'chain with O(4)',T+[c(2,2),d(2,2)],common=(4,)),
 row((3,3,1),'chain',T+[c(2,3),b(1)]),
 row((3,3,1),'unitary, one double line',[u(2,1),u(3),u(2)],'-='),
 row((3,2,2),'chain',T[:2]+[d(2,2),c(1),d(1)]),
 row((3,1,1,1,1),'chain',[d(1),c(1,1),b(1),c(1),b(1,2)]),
 row((3,1,1,1,1),'chain with O(2)',[d(1),c(1,1),b(1),c(1,1),d(1)],common=(4,)),
 row((3,1,1,1,1),'B3 shape',[u(2,2),u(2),u(1)],'->'),
 row((2,2,1,1,1),'b_n chain',[d(1),c(1,2),c(1),d(1)],'-<>',shifts=[(0,0,0,0),(0,0,1,0)]),
 row((2,2,1,1,1),'B3 shape',[u(1),u(2,1),u(1)],'->'),
]
half=lambda n,*z:[(0,)*n,tuple(int(i in z) for i in range(n))]            # all fluxes integer, or half-odd on the nodes z
def halves(n,y,z):                                                          # the same, independently for two groups of nodes
    return [tuple(int(i in w) for i in range(n)) for w in ((),y,z,y+z)]
# Further quivers found by the tree search, one for each class of quivers that differ by a rewriting or by the place where an overall U(1) is removed.
# (3,2,2): the closure is not normal; the rows give its normalisation, which is the closure of (2^4) of so(8) and, by triality, of (3,1^5) of so(8).
# 'box at a double edge': the box takes half-odd fluxes and stands for a flavour at the end of a double edge, which gives the same exponent:
# U(2)[2] = 1 flavour with charges 2m, Sp(1)[4] = 2 half-hypers with charges 2m, SO(4)[2] = 1 half-hyper with charges 2m.
MORE=[
 row((3,2,2),'D4 shape',[u(2),u(2,2),u(1),u(1)],'0-1 0-2 0-3'),
 row((3,2,2),'chain of (3,1^5) of so(8)',[d(1),c(1,1),b(1),c(1),b(1),c(1,3)]),
 row((3,2,2),'as so(8)',[c(1),d(1),d(1),c(1),d(1),d(1)],'0-1 0-2 0=3 3-4 3-5',shifts=half(6,0,1,2,3,4,5)),
 row((3,2,2),'as so(8)',[c(1),d(1),d(1),c(1,1),b(1),c(1,3)],'0-1 0-2 0>3 3-4 4-5',shifts=half(6,0,1,2)),
 row((3,2,2),'as so(8)',[u(2),u(1),u(1),c(1),c(1,4)],'0-1 0-2 0-3 3>4',shifts=half(5,0,1,2,3)),
 row((3,2,2),'as so(8)',[c(1,4),c(1),d(2),c(1),d(1)],'<->-',shifts=half(5,1,2)),
 row((3,2,2),'as so(8)',[u(1),u(2),c(1),c(1,1),b(1,2)],'<->-',shifts=half(5,1,2)),
 row((3,2,2),'as so(8)',[c(1),d(1),d(1),c(1),c(1,2),d(1)],'0-1 0-2 0=3 3>4 4-5',shifts=half(6,0,1,2,3)),
 row((3,2,2),'as so(8)',[u(1),u(2),c(1),c(1),u(1)],'<-=>',shifts=half(5,1,2,3)),
 row((3,2,2),'as so(8)',[d(1),c(1,2),c(1),c(1),c(1,2),d(1)],'-<=>-',shifts=half(6,2,3)),
 row((3,2,2),'as so(8), box at a double edge',[u(1),u(2),u(2),c(1,4)],'<--',shifts=half(4,1,2,3)),
 row((3,2,2),'as so(8)',[d(1),c(1,2),c(1,2),c(1),c(1),d(1)],'--<=>',shifts=half(6,3,4)),
 row((3,2,2),'new, adjoint, box at a double edge',[u(2,2),u(2),a(2)],'--',shifts=half(3,0,1,2)),
 row((3,2,2),'new',[d(1),c(1),d(2),c(1),d(1)],'=->-',shifts=half(5,0,1,2)),
 row((3,2,2),'new',[u(1),u(2),c(1),c(1,2),d(1)],'=->-',shifts=half(5,0,1,2)),
 row((3,2,2),'new',[c(1),d(1),d(1),c(1,2),c(1),d(1)],'0-1 0-2 0>3 4>3 4=5',shifts=halves(6,(0,1,2),(4,5))),
 row((3,2,2),'new, adjoint',[d(1),c(1),c(1,2),c(1),a(2)],'<><-',shifts=halves(5,(1,),(3,4))),
 row((3,2,2),'new',[d(1),c(1),c(1,2),c(1),c(1,2),d(1)],'=><>-',shifts=halves(6,(0,1),(3,))),
 row((3,1,1,1,1),'adjoint',[u(1),u(2,1),a(2)],'--'),
 row((3,1,1,1,1),'adjoint',[a(2),c(1),c(1,2),d(1)],'->-',shifts=half(4,0,1)),
 row((3,1,1,1,1),'one double edge',[c(1),d(1),d(1),c(1),d(1)],'0-1 0-2 0=3 3>4',shifts=half(5,0,1,2,3)),
 row((3,1,1,1,1),'one double edge',[c(1),d(1),d(1),c(1,1),b(1,2)],'0-1 0-2 0>3 3-4',shifts=half(5,0,1,2)),
 row((3,1,1,1,1),'two double edges',[u(1),u(2),c(1),c(1,4)],'<->',shifts=half(4,1,2)),
 row((3,1,1,1,1),'two double edges',[d(1),c(1,2),c(1),c(1),d(1)],'-<=>',shifts=half(5,2,3)),
 row((3,1,1,1,1),'three double edges',[d(1),c(1),c(1,2),c(1),d(1)],'<><=',shifts=halves(5,(1,),(3,4))),
 row((3,1,1,1,1),'box at a double edge',[u(2),u(1),u(1),c(1,4)],'0-1 0-2 0-3',shifts=half(4,0,1,2,3)),
 row((3,1,1,1,1),'box at a double edge',[c(1,4),d(2),c(1),d(1)],'->-',shifts=half(4,0,1)),
 row((2,2,1,1,1),'one double edge',[c(1),d(1),d(1),d(1)],'0-1 0-2 0>3',shifts=half(4,0,1,2)),
 row((2,2,1,1,1),'box at a double edge',[d(1),c(1),d(2,2)],'-<',shifts=half(3,2)),
]
NM={'a':lambda r:'U(%d)+adj'%r,'d':lambda r:'SO(%d)'%(2*r),'b':lambda r:'SO(%d)'%(2*r+1),'c':lambda r:'Sp(%d)'%r,'u':lambda r:'U(%d)'%r}
SY={'-':' - ','=':' = ','>':' => ','<':' <= ','>>':' =3> ','<<':' <3= '}; FL={'-':'-','=':'=','>':'<','<':'>','>>':'<<','<<':'>>'}
def nm(n): return NM[n[0]](n[1])+('[%d]'%n[2] if n[2] else '')
def show(nodes,edges):
    """a chain as a chain; otherwise a tree written from its centre, legs in braces"""
    nb={i:[] for i in range(len(nodes))}
    for i,j,k in edges: nb[i].append((j,k)); nb[j].append((i,FL[k]))
    if all(len(v)<=2 for v in nb.values()):
        i=min(x for x in nb if len(nb[x])<=1); p=None; s=nm(nodes[i])
        while True:
            nx=[(j,k) for j,k in nb[i] if j!=p]
            if not nx: return s
            p,(i,k)=i,nx[0]; s+=SY[k]+nm(nodes[i])
    r=max(nb,key=lambda x:len(nb[x]))
    def st(i,p):
        L=sorted(SY[k]+st(j,i) for j,k in nb[i] if j!=p); return nm(nodes[i])+(L[0] if len(L)==1 else ' {'+' , '.join(x.strip() for x in L)+'}' if L else '')
    return st(r,None)
def setup(nodes,edges,shift):
    n=len(nodes); s={0:1}; todo=list(edges)
    from fractions import Fraction as F
    while todo:
        for e in todo:
            i,j,k=e; q={'-':1,'=':1,'>':2,'<':F(1,2),'>>':3,'<<':F(1,3)}[k]                    # s_i/s_j
            if i in s: s[j]=F(s[i])/q
            elif j in s: s[i]=F(s[j])*q
            else: continue
            todo.remove(e); break
    m=min(s.values()); s=[int(s[i]/m) for i in range(n)]                    # scaled fluxes L_i = 2 s_i m_i: ordinary edges everywhere
    return s,[(2*a,a*z) for a,z in zip(s,shift)]                            # L_i in  (period) Z + (offset)
def energy(nodes,edges,s,k):
    """8 Delta for one level of the scaled fluxes"""
    e=0; Z=3 if any('>>' in d[2] or '<<' in d[2] for d in edges) else 1; occ=[(a if isinstance(a,int) else sum(a)) for a in k]
    for (T,r,f),a,q,w in zip(nodes,k,occ,s):
        if T=='a': v=0
        elif T=='u': v=-sum(p*(r-p) for p in a)*2
        else: v=-4*(comb(r,2)-comb(r-q,2))-{'d':0,'b':2,'c':4}[T]*q
        v+=f*q; assert 2*Z*v%w==0; e+=2*Z*v//w
    for i,j,kd in edges:
        (T,r,_),(U,p,_)=nodes[i],nodes[j]; w=min(s[i],s[j])
        if T in 'ua' and U in 'ua': v=sum(a*(p-b)+(r-a)*b for a,b in zip(k[i],k[j]))
        else:
            v=2*(r*p-(r-occ[i])*(p-occ[j]))
            if T=='b': v+=occ[j]
            if U=='b': v+=occ[i]
        if kd=='=': v*=2
        assert 2*Z*v%w==0; e+=2*Z*v//w
    return e
def states(nodes):
    ax=[]
    for T,r,f in nodes: ax.append([(p,q) for p in range(r+1) for q in range(r+1-p)] if T in 'ua' else list(range(r+1)))
    S=list(itertools.product(*ax)); w=lambda k:sum(a if isinstance(a,int) else sum(a) for a in k); S.sort(key=w); return S
def solve(nodes,edges,shift,minus=(),M=None):
    """one lattice copy as a power series in u; returns (series, order of x in u, bound on the degree of the denominator)"""
    s,step=setup(nodes,edges,shift); S=states(nodes); E={k:energy(nodes,edges,s,k) for k in S}
    per=reduce(lambda a,b:a*b//gcd(a,b),[p for p,_ in step]); assert all(E[k]>0 for k in S[1:]),'not a good quiver'
    g=reduce(gcd,[p for p,_ in step]+[q for _,q in step]); step=[(p//g,q//g) for p,q in step]; per//=g; E={k:v*g for k,v in E.items()}
    Z=24 if any('>>' in d[2] or '<<' in d[2] for d in edges) else 8; h=reduce(gcd,E.values(),Z); E={k:v//h for k,v in E.items()}; X=Z//h
    hop=[[(l-q)%p==0 for p,q in step] for l in range(per)]                # may node i end at a level l = residue mod per?
    vals=sorted(set(E.values())-{0}); den=0
    low=lambda k:[k[:i]+((a-1,) if isinstance(a,int) else (t,))+k[i+1:] for i,a in enumerate(k) for t in ([None] if isinstance(a,int) else [(a[0]-1,a[1]),(a[0],a[1]-1)]) if (a>0 if isinstance(a,int) else min(t)>=0)]
    if M is None:
        for v in vals:                                                    # longest chain through states with E=v
            best={}
            for k in S: best[k]=max([best[j] for j in low(k)],default=0)+(E[k]==v)
            den+=v*per*max(best.values())
        for T,r,f in nodes: den+=X*sum(range(1,r+1) if T in 'ua' else [2*x for x in range(1,r+1)])
        return den,X
    ctx.cap=M+1
    geo=lambda q:fmpz_series([1 if i%q==0 else 0 for i in range(M+1)],M+1)
    fac=[fmpz_series([1],M+1)]; evn=[fmpz_series([1],M+1)]
    for q in range(1,max(r for _,r,_ in nodes)+1): fac.append(fac[-1]*geo(X*q)); evn.append(evn[-1]*geo(2*X*q))
    def zero(T,z,neg):
        if T in 'ua': return fac[z]
        if T in 'bc': return evn[z]
        if z==0: return None if neg else fmpz_series([2],M+1)
        if neg: return evn[z]*fmpz_series([1]+[0]*(X*z-1)+[-1],M+1)       # 1/(1+x^z) instead of 1/(1-x^z)
        return evn[z-1]*geo(X*z)
    def shift_(a,e): return a*fmpz_series([0]*e+[1],M+1) if e<=M else fmpz_series([0],M+1)
    W=[{} for _ in range(per)]; Tn=[[{} for _ in range(len(nodes)+1)] for _ in range(per)]; O=fmpz_series([0],M+1)
    for k in S:
        R=[]
        for l in range(per):                                             # level l: node i may step down if hop[l][i]
            part=[]; tot=O
            for i,(T,r,f) in enumerate(nodes):
                if hop[l][i]:
                    a=k[i]
                    if isinstance(a,int): L=[(fac[j],k[:i]+(a-j,)+k[i+1:]) for j in range(1,a+1)]
                    else: L=[(fac[x]*fac[y],k[:i]+((a[0]-x,a[1]-y),)+k[i+1:]) for x in range(a[0]+1) for y in range(a[1]+1) if x or y]
                    for z,j in L: tot=tot+z*Tn[l][i][j]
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
        for l in range(per):
            Tn[l][0][k]=W[(l+1)%per][k]
            for i in range(len(nodes)): Tn[l][i+1][k]=W[(l+1)%per][k]+R[l][1][i]
    H=O
    for k in S:
        f_=W[1%per][k]; good=True
        for i,((T,r,_),a,(p,q)) in enumerate(zip(nodes,k,step)):
            z=r-(a if isinstance(a,int) else sum(a))
            if z and q%p: good=False; break
            y=zero(T,z,i in minus)
            if y is None: good=False; break
            f_=f_*y
        if good: H=H+f_
    return H,X
def hilb(nodes,edges,M,shifts=None,common=()):
    """list of coefficients of x^0..x^M, x = t^2"""
    n=len(nodes); shifts=shifts or [(0,)*n]; tot=[0]*(M+1)
    for sh in shifts:
        for mn in [()]+([tuple(common)] if common else []):
            _,X=solve(nodes,edges,sh); top=X*M; h,X=solve(nodes,edges,sh,mn,top); v=[int(y) for y in (list(h)+[0]*(top+1))[:top+1]]
            assert not any(y for i,y in enumerate(v) if i%X),'odd powers of t'
            tot=[a+z for a,z in zip(tot,v[::X])]
    if common: assert all(v%2==0 for v in tot); tot=[v//2 for v in tot]
    return tot
def numerator(h,D,K): return [sum((-1)**i*comb(2*D,i)*h[k-i] for i in range(min(k,2*D)+1)) for k in range(K+1)]
def orbit(lam):
    D=dimorb('so',lam)//2; n=numerator(list(hseries('so',lam,D+1)),D,D+1); assert n[D+1]==0 and n[:D+1]==n[:D+1][::-1]; return D,n[:D+1]
def check(lam,q,e,opt):
    """None if the quiver agrees with the orbit to all orders, otherwise the first terms"""
    D,n=orbit(lam); assert sum(z[1] for z in q)==D
    M=sum(-(-a//z) for a,z in [solve(q,e,sh) for sh in opt.get('shifts',[(0,)*len(q)])])*(2 if opt.get('common') else 1)+2*D
    h=hilb(q,e,M,opt.get('shifts'),opt.get('common',())); num=numerator(h,D,M); ok=num[:D+1]==n and not any(num[D+1:]); return ok,M,h
if __name__=='__main__':
    for lam,name,q,e,opt in TABLE+MORE:
        t=time.time(); ok,M,h=check(lam,q,e,opt)
        print('%-14s %-20s %-66s %-24s %s  (to t^%d, %.0fs)  %s'%(''.join(map(str,lam)),name,show(q,e),opt or '','EQUAL to all orders' if ok else 'DIFFERS',2*M,time.time()-t,h[:5]),flush=True)
