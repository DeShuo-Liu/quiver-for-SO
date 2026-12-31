"""python3 test_matrix.py Nmin Nmax    (needs python-flint)
so(N): builds an antisymmetric matrix X from the quiver data of quiver.py and tests that X is nilpotent with Jordan type lambda.
data: numbers w_{n,i} (scalars of node n) and u+_{n,i}, all random modulo p.  chi_n(z)=z^(n-2r_n) prod_i (z^2-w_{n,i}^2)
v_n = sum_i (u+_i e_i + u-_i e_-i) + Z_n e_0 ,   e_(+-i), e_0 = eigenvectors of X_n for +-w_{n,i}, 0 with last entry 1,   u+u- = chi_{n+1}(w)chi_{n-1}(w)/chi_n'(w)^2
Z_n = i p_{n-1} p_{n+1}/p_n^2  for Sp nodes without box (middle of a pair of equal even entries), 0 for all others;  p_n = prod_i w_{n,i}"""
import sys,random
from flint import nmod_mat, nmod
from quiver import partitions,ok
P=(1<<61)-31
inv=lambda x:pow(x%P,P-2,P)
def sqrtm1():
    g=2
    while True:
        r=pow(g,(P-1)//4,P)
        if r*r%P==P-1: return r
        g+=1
I=sqrtm1()
def ranks(l):
    N=sum(l); L=list(l)+[0]*(N-len(l)); s=[0]
    for x in L: s.append(s[-1]+x-1)
    r=[0]*(N+1); C=[False]*(N+1)
    for p in range(0,N+1): r[N-p]=s[p]//2; C[N-p]=s[p]%2==1
    return N,L,s,r,C
def build(l,rng,sign=1,zero=True):
    N,L,s,r,C=ranks(l); w=[[rng.randrange(1,P) for _ in range(r[n])] for n in range(N+1)]
    def chi(n,z):
        v=pow(z,n-2*r[n],P)
        for a in w[n]: v=v*(z*z-a*a)%P
        return v
    def dchi(n,i):
        z=w[n][i]; v=pow(z,n-2*r[n],P)*2*z%P
        for j,a in enumerate(w[n]):
            if j!=i: v=v*(z*z-a*a)%P
        return v
    def prod(a):
        v=1
        for x in a: v=v*x%P
        return v
    X=nmod_mat(1,1,[0],P); U={}
    for n in range(1,N):
        eye=nmod_mat(n,n,[int(i==j) for i in range(n) for j in range(n)],P); eps=nmod_mat(n,1,[0]*(n-1)+[1],P); v=nmod_mat(n,1,[0]*n,P)
        for i,a in enumerate(w[n]):
            Q=chi(n+1,a)*chi(n-1,a)%P*inv(dchi(n,i)**2)%P; up=rng.randrange(1,P); um=Q*inv(up)%P; U[n,i]=(up,um)
            for b,u in ((a,up),(P-a,um)):
                # eigenvector with last entry 1 : solve on the corner n-1
                if n==1: raise ValueError
                A=nmod_mat(n-1,n-1,[int(b*(j==k)-int(X[j,k]))%P for j in range(n-1) for k in range(n-1)],P); y=A.solve(nmod_mat(n-1,1,[int(X[j,n-1]) for j in range(n-1)],P)); e=nmod_mat(n,1,[int(y[j,0]) for j in range(n-1)]+[1],P)
                v=v+e*u
        if C[n] and zero:
            m=(n-2*r[n]-1)   # X^m prod(X^2-w^2) eps with m = (size of the largest block) - 1 = lambda_{p+1}
            m=L[N-n]; e=eps
            for _ in range(m): e=X*e
            for a in w[n]: e=X*(X*e)-e*(a*a%P)
            c=int(e[n-1,0]); assert c; e=e*inv(c); Z=sign*I*prod(w[n-1])*prod(w[n+1])%P*inv(prod(w[n])**2)%P; v=v+e*Z; U[n,'Z']=Z
        X=nmod_mat(n+1,n+1,[(int(X[j,k]) if j<n and k<n else int(v[j,0]) if j<n and k==n else (-int(v[k,0]))%P if j==n and k<n else 0) for j in range(n+1) for k in range(n+1)],P)
    return X,w,U
def jordan(X,N):
    rk=[N]; Y=X
    while True:
        rk.append(Y.rank())
        if rk[-1]==0 or (len(rk)>2 and rk[-1]==rk[-2]): break
        Y=Y*X
    if rk[-1]: return None
    d=[rk[i]-rk[i+1] for i in range(len(rk)-1)]           # number of blocks of size >= i+1
    return tuple(sum(1 for x in d if x>j) for j in range(d[0]))
if __name__=='__main__':
    a,b=int(sys.argv[1]),int(sys.argv[2]); rng=random.Random(7)
    for N in range(a,b+1):
        tot=good=0
        for l in partitions(N):
            if not ok('so',l) or l[0]==1: continue
            X,w,U=build(l,rng); t=jordan(X,N); tot+=1; good+=t==tuple(l)
            if t!=tuple(l): print('DIFFERENT',l,t)
        print('so(%d): %d orbits, matrix built from the quiver data has Jordan type lambda: %d'%(N,tot,good),flush=True)
