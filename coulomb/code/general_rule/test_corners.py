"""generic corners of a random element of a nilpotent orbit (no quiver used): python3 test_corners.py so|sp Nmin Nmax   (needs python-flint)
X in O_lambda, U a random subspace of dimension p (p even for sp), Y = compression of X to the orthogonal complement of U.
test:  Y has 2*floor(s_p/2) nonzero eigenvalues, all different, and its nilpotent part has Jordan type (l_{p+1},l_{p+2},...) for s_p even, (l_{p+1}+1,l_{p+2},...) for s_p odd"""
import sys,random
from flint import nmod_mat,nmod_poly
from quiver import partitions,ok
P=(1<<61)-31
def mat(rows): return nmod_mat(len(rows),len(rows[0]),[x%P for r in rows for x in r],P)
def normal_form(alg,l):
    """X and the Gram matrix G of a form with X^T G + G X = 0"""
    N=sum(l); X=[[0]*N for _ in range(N)]; G=[[0]*N for _ in range(N)]; e=0 if alg=='so' else 1; l=list(l); o=0
    while l:
        a=l.pop(0)
        if (a%2==1)==(alg=='so'):                      # single block: <X^i e, X^j e> = (-1)^i for i+j=a-1
            for i in range(a):
                if i+1<a: X[o+i+1][o+i]=1
                G[o+i][o+a-1-i]=(-1)**i
            o+=a
        else:
            assert l.pop(0)==a
            for i in range(a):
                if i+1<a: X[o+i+1][o+i]=1; X[o+a+i+1][o+a+i]=1
                G[o+i][o+a+a-1-i]=(-1)**i; G[o+a+a-1-i][o+i]=(-1)**i*(1 if alg=='so' else -1)
            o+=2*a
    X=mat(X); G=mat(G); assert X.transpose()*G+G*X==mat([[0]*N]*N) and G.transpose()==(G if alg=='so' else G*(P-1)); return X,G
def jordan0(Y,n):
    """Jordan type of the nilpotent part of Y and the characteristic polynomial"""
    rk=[n]; Z=Y
    while True:
        rk.append(Z.rank())
        if rk[-1]==rk[-2]: break
        Z=Z*Y
    d=[a-b for a,b in zip(rk,rk[1:]) if a>b]; return tuple(sum(1 for x in d if x>j) for j in range(d[0])) if d else ()
def test(alg,l,rng):
    N=sum(l); L=list(l)+[0]*(N-len(l)); X,G=normal_form(alg,l); s=0; good=True; res=[]
    for p in range(1,N):
        s+=L[p-1]-1
        if alg=='sp' and p%2: continue
        U=mat([[rng.randrange(P) for _ in range(p)] for _ in range(N)]); C=(U.transpose()*G); K,rk=C.nullspace(); n=N-p; assert rk==n
        W=nmod_mat(N,n,[int(K[i,j]) for i in range(N) for j in range(n)],P); g=W.transpose()*G*W; Y=g.inv()*(W.transpose()*G*X*W)
        t=jordan0(Y,n); want=[L[p]+s%2]+L[p+1:]; want=tuple(x for x in want if x>0); r=2*(s//2); f=Y.charpoly(); c=[int(x) for x in f.coeffs()]; q=nmod_poly(c[n-r:],P); sq=q.gcd(q.derivative()).degree()==0 if r else True
        ok_=t==want and all(x==0 for x in c[:n-r]) and (r==0 or c[n-r]!=0) and sq; good&=ok_
        if not ok_: print('DIFFERENT',alg,l,'p',p,'type',t,'expected',want,'s',s)
    return good
if __name__=='__main__':
    alg,a,b=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]); rng=random.Random(3)
    for N in range(a,b+1):
        if alg=='sp' and N%2: continue
        L=[l for l in partitions(N) if ok(alg,l) and l[0]>1]; g=sum(test(alg,l,rng) for l in L); print('%s, N = %d: %d orbits, corners as stated: %d'%(alg,N,len(L),g),flush=True)
