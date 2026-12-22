"""Reference Hilbert series of the closure of the orbit [2^(2k),1^(N-4k)] of so(N), N >= 4k+1:
   HS = sum over a1>=...>=ak>=0 of dim V_(a1,a1,...,ak,ak) t^(2(a1+...+ak))   (so(N) highest weights)."""
import itertools, sys
from fractions import Fraction as Fr
def dimB(n,lam):
    rho=[Fr(2*(n-i)-1,2) for i in range(n)]; l=[Fr(x) for x in lam]; num=1; den=1
    for i in range(n):
        num*=(l[i]+rho[i]); den*=rho[i]
        for j in range(i+1,n):
            num*=(l[i]+rho[i]-l[j]-rho[j])*(l[i]+rho[i]+l[j]+rho[j]); den*=(rho[i]-rho[j])*(rho[i]+rho[j])
    return int(num/den)
def dimD(n,lam):
    rho=[Fr(n-1-i) for i in range(n)]; l=[Fr(x) for x in lam]; num=1; den=1
    for i in range(n):
        for j in range(i+1,n):
            num*=(l[i]+rho[i]-l[j]-rho[j])*(l[i]+rho[i]+l[j]+rho[j]); den*=(rho[i]-rho[j])*(rho[i]+rho[j])
    return int(num/den)
def parts(total,k,mx=None):
    if k==0:
        if total==0: yield ()
        return
    mx=total if mx is None else min(mx,total)
    for a in range(mx,-1,-1):
        for rest in parts(total-a,k-1,a): yield (a,)+rest
def orbit(N,k,K):
    """coefficients of t^0,t^2,...,t^(2K)"""
    n=N//2; f=dimB if N%2 else dimD
    assert 2*k<=n and N>=4*k+1
    out=[]
    for d in range(K+1):
        s=0
        for a in parts(d,k):
            lam=[]
            for x in a: lam+=[x,x]
            lam+=[0]*(n-2*k)
            s+=f(n,lam)
        out.append(s)
    return out
if __name__=='__main__':
    print('so9  k=2',orbit(9,2,5),' (Molien-Weyl: 1,36,621,6776,53160,324648)')
    print('so10 k=2',orbit(10,2,4),' (MW: 1,45,980,13584,135540)')
    print('so11 k=2',orbit(11,2,5),' (MW: 1,55,1474,25233,310970,2965710)')
    print('so12 k=2',orbit(12,2,4),' (MW: 1,66,2133,44121,656667)')
    print('so7  k=1',orbit(7,1,4))
    for N in (13,14,15,16,17): print('so%d k=3'%N,orbit(N,3,4))
    for N in (17,18,19,20): print('so%d k=4'%N,orbit(N,4,4))
