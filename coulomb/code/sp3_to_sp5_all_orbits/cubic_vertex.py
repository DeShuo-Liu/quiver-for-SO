"""A monopole formula with cubic vertices for the orbits (4,1^6) and (4,2,1^4) of sp(5).  It is not a quiver with edges only, so it is not in the list.

nodes     Sp(1) nodes a_1..a_5, each with one SO(2) leg (ordinary edge), and three Sp(1) nodes g_1, g_2, g_3
vertices  half-hypermultiplets in the (2,2,2) of three Sp(1) nodes: 2 Delta gets |a+b+c| + |a+b-c| + |a-b+c| + |a-b-c|.  S(a) is the sum over the g's with the vertices
          (a1,a2,g1) (g1,a5,g2) (g2,0,g3) (g3,a3,a4)
(4,1^6)   the a's enter the vertices with twice their fluxes, integer g: sum over a of the legs times S(2a).  Rank 13
(4,2,1^4) two copies of the g's: sum over a of the legs times S(a)^2 is the double cover (the ring in section 5 of the note, rank 16), and half the sum of this and of the same with S(a;t)^2 -> S(a;t^2),
          2 Delta unchanged, is the orbit
All fluxes are doubled integers here (n = 2 x flux).  usage: python3 cubic_vertex.py K, compares through t^K"""
import sys, itertools
import numpy as np
from math import comb
from evaluate import SER,COV
def orb(name,K):
    D,n=SER[name]; return [sum(n[j]*comb(2*D-1+k-j,k-j) for j in range(min(k,D)+1)) for k in range(K+1)]
K=int(sys.argv[1]) if len(sys.argv)>1 else 12
def mul(a,b): return np.convolve(a,b)[:K+1]
def shift(a,k):
    r=np.zeros(K+1,dtype=object)
    if k<=K: r[k:]=a[:K+1-k]
    return r
def geo(d,s=None):
    r=np.zeros(K+1,dtype=object); r[::d]=1; return r
P0,P1=geo(4),geo(2)                 # Sp(1) node: 1/(1-t^4) at zero flux, 1/(1-t^2) otherwise
def P(n): return P0 if n==0 else P1
def tri(a,b,c):                     # doubled fluxes; 2 Delta = sum over 4 of |a+-b+-c| (/2 because the fluxes are doubled)
    s=abs(a+b+c)+abs(a+b-c)+abs(a-b+c)+abs(a-b-c); assert s%2==0; return s//2
def leg(n):
    """Sp(1) node of doubled flux n with its SO(2) leg: exponent offset and series; vector -4|a| = -2n; edge |q+a|+|q-a|, q = a mod 1"""
    r=np.zeros(K+1,dtype=object); off=-n        # lowest exponent -2n + n
    for q in range(-(n+2*K+4),n+2*K+5):
        if (q-n)%2: continue
        e=-2*n+(abs(q+n)+abs(q-n))//2
        if e-off<=K: r[e-off]+=1
    return off,mul(mul(r,P1),P(n))
LEG={n:leg(n) for n in range(0,2*K+3)}
def S6(a,dbl,B=None):
    """S_6(a1..a5,0): vertices (a1,a2,g1)(g1,a5,g2)(g2,0,g3)(g3,a3,a4); dbl: the five fluxes enter doubled and g is any integer; returns series times t^{sum of leg offsets}"""
    off=sum(LEG[x][0] for x in a); c=2 if dbl else 1; m=[c*x for x in a]
    B=B or 2*K+max(m)*2+4
    if dbl: G1=G2=G3=[g for g in range(0,B+1,2)]
    else:
        G1=[g for g in range(0,B+1) if (g+m[0]+m[1])%2==0]; G2=[g for g in range(0,B+1) if (g+m[0]+m[1]+m[4])%2==0]; G3=G2
        if (m[2]+m[3]-m[0]-m[1]-m[4])%2: return None
    # exponents may be negative with the offset of the legs, so keep a common offset
    A1={g:tri(m[0],m[1],g)-2*g for g in G1}; A3={g:tri(m[2],m[3],g)-2*g for g in G3}
    best={}
    out=np.zeros(K+1,dtype=object); lo=off
    # transfer
    v3={}
    for g2 in G2:
        d={}
        for g3 in G3:
            e=A3[g3]+tri(g2,0,g3)
            d.setdefault(e,np.zeros(K+1,dtype=object)); d[e]=d[e]+P(g3)
        mn=min(d); s=np.zeros(K+1,dtype=object)
        for e,x in d.items():
            if e-mn<=K: s+=shift(x,e-mn)
        v3[g2]=(mn-2*g2,mul(s,P(g2)))
    d={}
    for g1 in G1:
        for g2 in G2:
            e=A1[g1]+tri(g1,m[4],g2)+v3[g2][0]
            d.setdefault(e,np.zeros(K+1,dtype=object)); d[e]=d[e]+mul(v3[g2][1],P(g1)) if e<=K+2*sum(a)+4 else d[e]
    mn=min(d); s=np.zeros(K+1,dtype=object)
    for e,x in d.items():
        if e-mn<=K: s+=shift(x,e-mn)
    return mn,s
def tuples(dbl,sq):
    """all (a1..a5), doubled, with even sum, up to the order needed"""
    seen={}
    def low(a):
        key=(tuple(sorted(a[:2])),a[4],tuple(sorted(a[2:4])))
        if key not in seen: seen[key]=S6(a,dbl)
        return seen[key]
    N=K+1
    for a in itertools.product(range(0,N+1),repeat=5):
        if sum(a)%2 or a[0]>a[1] or a[2]>a[3] or sum(a)>N: continue
        w=(1 if a[0]==a[1] else 2)*(1 if a[2]==a[3] else 2); yield a,w,low
def total(dbl,mode):
    H=np.zeros(K+1,dtype=object); T=np.zeros(K+1,dtype=object)
    for a,w,low in tuples(dbl,mode):
        r=low(a)
        if r is None: continue
        mn,s=r; off=sum(LEG[x][0] for x in a); L=np.zeros(K+1,dtype=object); L[0]=1
        for x in a: L=mul(L,LEG[x][1])
        if mode==1:
            e=off+mn; assert e>=0,(a,e)
            if e<=K: H+=w*shift(mul(L,s),e)
        else:
            e=off+2*mn; assert e>=0,(a,e)
            if e<=K:
                H+=w*shift(mul(L,mul(s,s)),e); s2=np.zeros(K+1,dtype=object); s2[::2]=s[:K//2+1]; T+=w*shift(mul(L,s2),e)
    return H,T
H,_=total(True,1); A=[int(x) for x in H][::2]; B=orb('sp5_4.1.1.1.1.1.1',K//2); print('(4,1^6)   ',A,'odd powers' if any(H[1::2]) else '','equal through t^%d'%(2*(K//2)) if A==B else 'DIFFERENT')
H,T=total(False,2); c=COV['sp5_4.2.1.1.1.1~0']['series'][::2][:K//2+1]; A=[int(x) for x in H][::2]; print('double cover of (4,2,1^4)',A,'equal through t^%d'%(2*(len(c)-1)) if A[:len(c)]==c else 'DIFFERENT')
A=[(int(x)+int(y))//2 for x,y in zip(H,T)][::2]; B=orb('sp5_4.2.1.1.1.1',K//2); print('(4,2,1^4) ',A,'equal through t^%d'%(2*(K//2)) if A==B else 'DIFFERENT')
