"""The two SO/Sp quivers of the minimal orbit (2^2,1^5) of so(9) are the case n = 4 of a pattern for the minimal orbit of so(2n+1), with 2n-4 nodes in the middle:
  B:  SO(2) - Sp(1)[2] - ... - Sp(1)[2] - SO(2)
  A:  the same with Sp(1) and SO(3) alternating and the last middle node a long Sp(1), flux in Z/2, joined to its two neighbours by double edges."""
from so9_all import *
def chainA(n):
    k=2*n-5; mid=[('c' if i%2==0 else 'b') for i in range(k)]                # middle nodes before the long one
    q=[d(1)]+[(x,1,0) for x in mid]+[c(1),d(1)]
    for i in range(1,k+1):                                                    # boxes: Sp(1) needs 6 half-hypers in all, SO(3) needs 4
        x=q[i][0]; w=0
        for j in (i-1,i+1): w+=2+(1 if q[j][0]=='b' else 0)
        q[i]=(x,1,{'c':6,'b':4}[x]-w)
    return q,'-'*k+'<>'
for n,K in ((3,8),(4,8),(5,6),(6,5)):
    lam=(2,2)+(1,)*(2*n-3); q,e=chainA(n); m=len(q); r=list(hseries('so',lam,K))
    a=hilbert(q,e,K,shifts=[(0,)*m,tuple(1 if i==m-2 else 0 for i in range(m))]); B_=[d(1)]+[c(1,2)]*(2*n-4)+[d(1)]; h=hilbert(B_,o(B_),K)
    print('so(%d)  A: %s   %s'%(2*n+1,show(q,e),'agrees through t^%d'%(2*K) if a==r else 'DIFFERS')); print('       B: %s   %s'%(show(B_,o(B_)),'agrees through t^%d'%(2*K) if h==r else 'DIFFERS'),r[:4],flush=True)
