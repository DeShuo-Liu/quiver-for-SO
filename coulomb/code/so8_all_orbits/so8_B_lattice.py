"""Quiver B of (3,2^2,1),  U(1) - U(2) - U(3) => Sp(1) <= U(1),  summed copy by copy over all eight lattice copies that its edges allow.
The weights of the double edges are 2m+-n (n = flux of Sp(1), m = flux of a U node).  So n is an integer and the m of U(3) and of the last U(1) are integer
or half-odd independently, or n is half-odd and they lie in Z+1/4 or Z+3/4 independently.  U(1) and U(2) on the left follow U(3).
Fluxes are stored times 4.     python3 so8_B_lattice.py 8 4      through t^8 with |flux| <= 4 (cutoff 3 is not enough for t^8)"""
import sys
from itertools import combinations_with_replacement
from collections import defaultdict
from fractions import Fraction
from jm import hseries
def casimirs(m):
    """degrees of the Casimir invariants of the unbroken part of U(r)"""
    n=defaultdict(int)
    for x in m: n[x]+=1
    return [j for k in n.values() for j in range(1,k+1)]
def product(degrees,K):
    s=[1]+[0]*K
    for d in degrees:
        for i in range(2*d,K+1): s[i]+=s[i-2*d]
    return s
def copy(long,short,last,K,B):
    """fluxes in long/4+Z on U(1), U(2), U(3), in short/4+Z on Sp(1), in last/4+Z on the last U(1): coefficients of t^0 ... t^K"""
    cls=lambda c:[x for x in range(-4*B,4*B+1) if (x-c)%4==0]
    q=lambda x:divmod(x,4)[0] if x%4==0 else 1/0                                # every exponent must be an integer
    L=cls(long); H=[0]*(K+1); U2=[(x,y) for x in L for y in L if x>=y]; legs={b:defaultdict(int) for b in U2}; right={}
    for b in U2:
        for a in L: legs[b][q(abs(a-b[0])+abs(a-b[1])-2*(b[0]-b[1]))]+=1
    for n in cls(short):
        if n>=0:
            right[n]=defaultdict(int)
            for p in cls(last): right[n][q(abs(2*p+n)+abs(2*p-n)-4*n)]+=1
    for c in combinations_with_replacement(L[::-1],3):                          # c[0]>=c[1]>=c[2]
        A,R=defaultdict(int),defaultdict(int); v=q(-4*(c[0]-c[2]))              # -2 (c0-c1 + c0-c2 + c1-c2)
        for b in U2:
            e=q(sum(abs(x-y) for x in b for y in c))
            for k,w in legs[b].items(): A[e+k,(1,1) if b[0]>b[1] else (1,2)]+=w
        for n in right:
            e=q(sum(abs(2*x+n)+abs(2*x-n) for x in c))
            for k,w in right[n].items(): R[e+k,(1,) if n else (2,)]+=w
        for (e,d),w in A.items():
            for (f,g),z in R.items():
                x=e+f+v; assert x>=0
                if x<=K:
                    for i,s in enumerate(product(casimirs(c)+[*d,*g,1,1],K-x)): H[x+i]+=w*z*s
    return H
def minimal_f4(k):
    """dimension of the representation with k times the highest root of F4 as highest weight (Weyl's formula)"""
    F=Fraction; R=[]
    for i in range(4):
        e=[F(0)]*4; e[i]=F(1); R.append(e)
        for j in range(i+1,4):
            for s in (1,-1): e=[F(0)]*4; e[i]=F(1); e[j]=F(s); R.append(e)
    R+=[[F(1,2),F(a,2),F(b,2),F(c,2)] for a in (1,-1) for b in (1,-1) for c in (1,-1)]; dot=lambda a,b:sum(x*y for x,y in zip(a,b))
    rho=[sum(r[i] for r in R)/2 for i in range(4)]; lam=[k+rho[0],k+rho[1],rho[2],rho[3]]; d=F(1)
    for r in R: d*=dot(lam,r)/dot(rho,r)
    return int(d)
if __name__=='__main__':
    K,B=int(sys.argv[1]),int(sys.argv[2]); bad=0
    C={c:copy(*c,K,B) for c in ((0,0,0),(2,0,2),(0,0,2),(2,0,0),(1,2,1),(1,2,3),(3,2,1),(3,2,3))}
    for c,h in C.items(): print('U(1),U(2),U(3) in Z+%d/4   Sp(1) in Z+%d/4   last U(1) in Z+%d/4   '%c,h[::2]); assert not any(h[1::2])
    I=[c for c in C if c[1]==0]; orb=lambda lam:list(hseries('so',lam,K//2))
    for name,L,ref in (('two copies, as in the note',[(0,0,0),(2,0,2)],orb((3,2,2,1))),('the four with integer Sp(1) flux',I,orb((2,2,2,2,1))),('all eight',list(C),[minimal_f4(k) for k in range(K//2+1)])):
        h=[sum(C[c][i] for c in L) for i in range(0,K+1,2)]; ok=h==ref; bad+=not ok
        print('%-34s %s  %s %s'%(name,h,'equals' if ok else 'DIFFERS from',{2:'(3,2^2,1) of so(8)',4:'(2^4,1) of so(9)',8:'the minimal orbit of F4'}[len(L)]))
    sys.exit(bad)
