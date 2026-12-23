"""The top Casimirs of the blocks X_8, X_7, X_6, X_5 written through powers of X (Jacobi's identity), checked on random matrices of each orbit."""
from blocks9 import *
rng=random.Random(11)
def jacobi(X):
    """det(x-X_n) = x^9 det[ sum_k (X^k)_ab x^(-k-1) ]_{a,b>n}  for n=2..8 at a random x"""
    N=9; x=mp.mpc(rng.randint(2,9),rng.randint(1,9)); R=mp.matrix(N); P=mp.eye(N)
    for k in range(9): R+=P/x**(k+1); P=P*X
    out=0
    for n in range(2,9):
        l=mp.det(x*mp.eye(n)-X[:n,:n]); r=x**9*mp.det(R[n:,n:]); out=max(out,abs(l-r)/abs(l))
    return out
f=lambda z:mp.nstr(z,8)
T=[('(9)','e_8(X_8) = (X^8)_99',(9,),lambda X:cas(X,8)[3]/(X**8)[8,8]),
 ('(7,1,1)','e_6(X_8) = (X^6)_99',(7,1,1),lambda X:cas(X,8)[2]/(X**6)[8,8]),
 ('(5,3,1)','e_4(X_8) = (X^4)_99',(5,3,1),lambda X:cas(X,8)[1]/(X**4)[8,8]),
 ('(5,2,2)','e_4(X_8) = (X^4)_99',(5,2,2),lambda X:cas(X,8)[1]/(X**4)[8,8]),
 ('(4,4,1)','e_6(X_7) = ((X^3)_89)^2',(4,4,1),lambda X:cas(X,7)[2]/(X**3)[7,8]**2),
 ('(2^4,1)','e_4(X_5) = Pf(X_6789)^2',(2,2,2,2,1),lambda X:cas(X,5)[1]/pf(X,(5,6,7,8))**2),
 ('(2^4,1)','e_2(X_7) = (X_89)^2',(2,2,2,2,1),lambda X:cas(X,7)[0]/X[7,8]**2),
 ('(2^2,1^5)','e_2(X_7) = (X_89)^2',(2,2,1,1,1,1,1),lambda X:cas(X,7)[0]/X[7,8]**2),
 ('(3,1^6)','e_2(X_8) = (X^2)_99',(3,1,1,1,1,1,1),lambda X:cas(X,8)[0]/(X**2)[8,8]),
 ('(3,2^2,1^2)','e_4(X_6) e_2(X_8) = [X_78 (X^2)_99 - X_79 (X^2)_89 + X_89 (X^2)_79]^2',(3,2,2,1,1),
   lambda X:cas(X,6)[1]*cas(X,8)[0]/(X[6,7]*(X*X)[8,8]-X[6,8]*(X*X)[7,8]+X[7,8]*(X*X)[6,8])**2)]
m2=lambda X:(X**2)
det3=lambda M,I:mp.det(mp.matrix([[M[i,j] for j in I] for i in I]))
T+=[('(3^2,1^3)','e_4(X_7) = (X^2)_88 (X^2)_99 - (X^2)_89^2',(3,3,1,1,1),lambda X:cas(X,7)[1]/((X**2)[7,7]*(X**2)[8,8]-(X**2)[7,8]**2)),
 ('(3^3)','e_4(X_7) = (X^2)_88 (X^2)_99 - (X^2)_89^2',(3,3,3),lambda X:cas(X,7)[1]/((X**2)[7,7]*(X**2)[8,8]-(X**2)[7,8]**2)),
 ('(3^3)','det (X^2)_{789} = Pf(X_6)^2',(3,3,3),lambda X:det3(X**2,(6,7,8))/pf(X,range(6))**2),
 ('(3^3)','e_2(X_8) = (X^2)_99',(3,3,3),lambda X:cas(X,8)[0]/(X**2)[8,8])]
for o,s,lam,g in T: print('%-12s %-75s ratios'%(o,s),[f(g(nilp(lam,rng))) for _ in range(3)])
rk=lambda M:sum(1 for s in mp.svd_c(M,compute_uv=False) if s>mp.mpf(10)**-20)
for lam,k in [((7,1,1),6),((5,3,1),4),((5,2,2),4),((5,1,1,1,1),4),((3,2,2,1,1),2),((3,3,3),2),((3,3,1,1,1),2),((4,4,1),3),((2,2,2,2,1),1),((2,2,1,1,1,1,1),1),((3,1,1,1,1,1,1),2)]: print(lam,'rank of X^%d ='%k,rk(nilp(lam,rng)**k))
print('Jacobi identity, largest relative error:',f(max(jacobi(nilp(l,rng)) for l in [(9,),(5,3,1),(4,4,1),(3,2,2,1,1),(2,2,2,2,1)])))
