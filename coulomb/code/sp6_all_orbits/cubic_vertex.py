"""A monopole formula with cubic vertices for the orbits (4,1^(2n-4)) and (4,2,1^(2n-6)) of sp(n).  It is not a quiver with edges only, so it is not in the list (section 5 of the note).

nodes     Sp(1) nodes a_1..a_n, each with one SO(2) leg (ordinary edge), and n-2 Sp(1) nodes g_1..g_(n-2)
vertices  half-hypermultiplets in the (2,2,2) of three Sp(1) nodes: 2 Delta gets |a+b+c| + |a+b-c| + |a-b+c| + |a-b-c|.  S(a) is the sum over the g's with the vertices
          (a_1,a_2,g_1) (g_1,a_3,g_2) (g_2,a_4,g_3) ... (g_(n-2),a_n,0)
(4,1^..)    the a's enter the vertices with twice their fluxes, integer g: sum over a of the legs times S(2a)
(4,2,1^..)  two copies of the g's: sum over a of the legs times S(a)^2 is the double cover, and half the sum of this and of the same with S(a;t)^2 -> S(a;t^2), 2 Delta unchanged, is the orbit
All fluxes are doubled integers here (2 x flux).  usage: python3 cubic_vertex.py n K, compares through t^K.  For n = 5 it is the formula of ../sp3_to_sp5_all_orbits/cubic_vertex.py"""
import sys,itertools,json,os
from collections import Counter
from math import comb,factorial
from sp6 import SER,COV,OLD
n=int(sys.argv[1]) if len(sys.argv)>1 else 6; K=int(sys.argv[2]) if len(sys.argv)>2 else 10
if n!=6: SER=json.load(open(OLD+'/numerators.json')); COV=json.load(open(OLD+'/double_covers.json'))
def orb(name):
    D,N=SER[name]; return [sum(int(N[j])*comb(2*D-1+k-j,k-j) for j in range(min(k,len(N)-1)+1)) for k in range(K//2+1)]
tri=lambda a,b,c: (abs(a+b+c)+abs(a+b-c)+abs(a-b+c)+abs(a-b-c))//2
def geo(A,d):
    """{exponent: coefficient} times 1/(1-t^d), up to the exponent TOP"""
    o={}
    for e,c in A.items():
        for f in range(e,TOP+1,d): o[f]=o.get(f,0)+c
    return o
def mul(A,B,top):
    o={}
    for e,c in A.items():
        for f,d in B.items():
            if e+f<=top: o[e+f]=o.get(e+f,0)+c*d
    return o
P=lambda g: 4 if g==0 else 2                                                # Sp(1) node: 1/(1-t^4) at zero flux, 1/(1-t^2) otherwise
def leg(m):
    """Sp(1) node of doubled flux m with its SO(2) leg: vector -2m, edge (|q+m|+|q-m|)/2 with q = m mod 2"""
    o={}
    for q in range(-(m+2*TOP+6),m+2*TOP+7):
        if (q-m)%2==0:
            e=-2*m+(abs(q+m)+abs(q-m))//2
            if e<=TOP: o[e]=o.get(e,0)+1
    return geo(geo(o,2),P(m))
def S(a,double):
    """sum over the g's, up to the exponent TOP + sum of the fluxes; the lowest exponents of the legs are minus the fluxes"""
    c=2 if double else 1; m=[c*x for x in a]; top=TOP+sum(a); B=top+max(m)+2; par=(lambda i: 0) if double else (lambda i: sum(m[:i])%2)
    G=range(par(2),B+1,2); v={g:{tri(m[0],m[1],g):1} for g in G}
    for i in range(2,n):                                                     # node g_(i-1), then the vertex (g_(i-1), a_(i+1), g_i), with g_(n-1) = 0
        nx={}
        for g,A in v.items():
            A={e-2*g:x for e,x in A.items()}
            B_={}
            for e,x in A.items():
                for f in range(e,top+4*B,P(g)): B_[f]=B_.get(f,0)+x
            for h in (range(par(i+1),B+1,2) if i<n-1 else (0,)):
                w=tri(g,m[i],h); d=nx.setdefault(h,{})
                for e,x in B_.items():
                    if e+w-2*h<=top: d[e+w]=d.get(e+w,0)+x                  # -2h of the next node is the smallest that can still come
        v={h:d for h,d in nx.items() if d}
    return {e:x for e,x in v.get(0,{}).items() if e<=top}
TOP=K; legs={m:leg(m) for m in range(0,2*K+3)}
def total(double,square):
    """the sum over the a's; with square also the sum in which every g counts once (exchange of the two equal copies: 2 Delta as before, the Casimir invariants at t^(2d))"""
    H=[0]*(K+1); H2=[0]*(K+1)
    for a in itertools.combinations_with_replacement(range(0,K+2),n):
        if sum(a)%2 or sum(a)>K+1: continue
        w=factorial(n); s=S(a,double); L={0:1}
        for x in Counter(a).values(): w//=factorial(x)
        for x in a: L=mul(L,legs[x],K+2*sum(a))
        for e,x in mul(L,mul(s,s,K+sum(a)) if square else s,K).items(): assert e>=0,(a,e); H[e]+=w*x
        if square:
            for e,x in mul(L,{2*e:x for e,x in s.items()},K).items(): H2[e]+=w*x
    return H,H2
nm=lambda l: 'sp%d_%s'%(n,'.'.join(map(str,l)))
ok=lambda A,B: 'equal through t^%d'%(2*(len(B)-1)) if A[:len(B)]==B else 'DIFFERENT '+str(B)
H,_=total(True,False); A=H[::2]; assert not any(H[1::2]); print('sp(%d) (4,1^%d)'%(n,2*n-4),A,ok(A,orb(nm((4,)+(1,)*(2*n-4)))),flush=True)
H,T=total(False,True); c=COV[nm((4,2)+(1,)*(2*n-6))+'~0']; c=(c['tseries'] if 'tseries' in c else c['series'])[::2][:K//2+1]; A=H[::2]; print('sp(%d) double cover of (4,2,1^%d)'%(n,2*n-6),A,ok(A,c))
A=[(x+y)//2 for x,y in zip(H,T)][::2]; print('sp(%d) (4,2,1^%d)'%(n,2*n-6),A,ok(A,orb(nm((4,2)+(1,)*(2*n-6)))))
