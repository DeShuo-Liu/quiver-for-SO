"""Why the ranks and the node types: the n x n blocks X_n of a random matrix X in a nilpotent orbit of so(9), n=2..8.
For each orbit: the number of non-zero eigenvalue pairs of X_n (rank of node n), and which products of the top Casimirs are squares of polynomials.
Complex floating point with 60 digits (mpmath)."""
import itertools,random
import mpmath as mp
mp.mp.dps=60
def nilp(lam,rng):
    """X^T=-X, Jordan type lam: Jordan blocks with an invariant symmetric form, then an orthonormal basis, then a random complex rotation"""
    N=sum(lam); J=mp.matrix(N); G=mp.matrix(N); p=0; L=list(lam); i=0
    while i<len(L):
        a=L[i]
        if a%2:
            for k in range(a-1): J[p+k,p+k+1]=1
            for k in range(a): G[p+k,p+a-1-k]=(-1)**k*(1 if (a-1)//2%2==0 else -1)
            p+=a; i+=1
        else:                                                              # pair of even blocks
            assert L[i+1]==a
            for k in range(a-1): J[p+k,p+k+1]=1; J[p+a+k,p+a+k+1]=-1
            for k in range(a): G[p+k,p+2*a-1-k]=1; G[p+2*a-1-k,p+k]=1
            p+=2*a; i+=2
    assert mp.norm(J.T*G+G*J)<1e-40,lam
    # G = A^T A  by symmetric elimination on a randomly rotated basis
    R=mp.matrix(N); 
    for x in range(N):
        for y in range(N): R[x,y]=mp.mpc(rng.randint(-9,9),rng.randint(-9,9))+(mp.mpf(1)/7 if x==y else 0)
    X=R**-1*J*R; G=R.T*G*R; A=mp.matrix(N)
    for k in range(N):
        A[k,k]=mp.sqrt(G[k,k]-sum(A[l,k]**2 for l in range(k)))
        for j in range(k+1,N): A[k,j]=(G[k,j]-sum(A[l,k]*A[l,j] for l in range(k)))/A[k,k]
    X=A*X*A**-1; assert mp.norm(X+X.T)/mp.norm(X)<1e-30
    return X/mp.norm(X)*5
def cas(X,n):
    """coefficients e_2, e_4, ... of the characteristic polynomial of the block (Faddeev-LeVerrier)"""
    B=X[:n,:n]; M=mp.eye(n); c=[mp.mpf(1)]
    for k in range(1,n+1): M=B*M if k==1 else B*(M); t=-sum(M[i,i] for i in range(n))/k; c.append(t); M=M+t*mp.eye(n)
    return [c[2*j] for j in range(1,n//2+1)]
def pf(X,idx):
    idx=list(idx)
    if not idx: return mp.mpf(1)
    return sum((-1)**(j-1)*X[idx[0],idx[j]]*pf(X,idx[1:j]+idx[j+1:]) for j in range(1,len(idx)))
if __name__=='__main__':
    rng=random.Random(5); small=mp.mpf(10)**-20
    orbits=[(9,),(7,1,1),(5,3,1),(5,2,2),(4,4,1),(5,1,1,1,1),(3,3,3),(3,3,1,1,1),(3,2,2,1,1),(2,2,2,2,1),(3,1,1,1,1,1,1),(2,2,1,1,1,1,1)]
    for lam in orbits:
        rk=[]
        for t in range(2):
            X=nilp(lam,rng); rk.append([max([j+1 for j,v in enumerate(cas(X,n)) if abs(v)>small],default=0) for n in range(2,9)])
        assert rk[0]==rk[1]; r=rk[0]; print('%-22s ranks of X_2..X_8: %s  sum %d'%(lam,r,sum(r)))
    print('perfect squares (ratio at three random points):')
    f=lambda z:mp.nstr(z,12)
    for name,lam,g in [('(4,4,1):  e_6(X_7) / ((X^3)_89)^2',(4,4,1),lambda X:cas(X,7)[2]/(X*X*X)[7,8]**2),
                       ('(2^4,1):  e_4(X_5) / Pf(X_6789)^2',(2,2,2,2,1),lambda X:cas(X,5)[1]/pf(X,(5,6,7,8))**2),
                       ('(2^4,1):  e_2(X_7) / (X_89)^2',(2,2,2,2,1),lambda X:cas(X,7)[0]/X[7,8]**2),
                       ('(2^2,1^5): e_2(X_7) / (X_89)^2',(2,2,1,1,1,1,1),lambda X:cas(X,7)[0]/X[7,8]**2)]:
        print('  ',name,[f(g(nilp(lam,rng))) for _ in range(3)])
