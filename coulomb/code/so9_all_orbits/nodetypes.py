"""Type of node n from geometry, exactly over a finite field.  f_n = top non-zero Casimir e_{2r}(X_n) of the n x n block of X in the orbit.
Test: restrict f_n to random rational curves X(u) = g(u) X g(u)^-1, g(u) = Cayley transform of K0 + u K1.  If f_n is the square of a function on the
orbit, or on a covering of it, every zero of f_n(u) has even order.  One zero of odd order shows that f_n is not a square.
If all orders are even, the square root is followed along a curve from X back to X, whose end point in SO(9) is an element z of the centraliser of X
that reverses two odd Jordan blocks.  If its sign changes for some z, the root is a function on a covering of the orbit only.
Output per node:  S = square of a function on the orbit,  o = square only on a covering,  x = not a square.
The table has SO(2r) exactly at the S.   One random matrix per orbit, so this is a test and not a proof.   Needs python-flint."""
import random,sys
from flint import nmod_poly,nmod_mat,nmod
p=(1<<61)-1; rng=random.Random(4)
def mat(M): return nmod_mat(len(M),len(M[0]),[int(x)%p for r in M for x in r],p)
def rnd(): return rng.randrange(p)
def start(lam):
    N=9; J=[[0]*N for _ in range(N)]; G=[[0]*N for _ in range(N)]; q=0; i=0
    while i<len(lam):
        a=lam[i]
        if a%2:
            for k in range(a-1): J[q+k][q+k+1]=1
            for k in range(a): G[q+k][q+a-1-k]=(-1)**k
            q+=a; i+=1
        else:
            for k in range(a-1): J[q+k][q+k+1]=1; J[q+a+k][q+a+k+1]=-1
            for k in range(a): G[q+k][q+2*a-1-k]=1; G[q+2*a-1-k][q+k]=1
            q+=2*a; i+=2
    J=mat(J); G=mat(G); S=mat([[rnd() for _ in range(N)] for _ in range(N)]); X=S.inv()*J*S; G=S.transpose()*G*S
    pos=[]; q=0                                                                # the odd blocks and the elements of the centraliser that reverse two of them
    for a in lam:
        if a%2: pos.append(range(q,q+a))
        q+=a
    zs=[S.inv()*mat([[(0 if i!=j else -1 if (i in A or i in B_) else 1) for j in range(N)] for i in range(N)])*S for x,A in enumerate(pos) for B_ in pos[:x]]
    B=[[int(i==j) for j in range(N)] for i in range(N)]                       # columns -> orthogonal basis (Gram-Schmidt)
    col=[mat([[B[i][j]] for i in range(N)]) for j in range(N)]; ds=[]
    for j in range(N):
        for k in range(j): col[j]=col[j]-col[k]*((col[k].transpose()*G*col[j])[0,0]/ds[k])
        ds.append((col[j].transpose()*G*col[j])[0,0])
    C=mat([[int(col[j][i,0]) for j in range(N)] for i in range(N)]); return C.inv()*X*C,ds,[C.inv()*z*C for z in zs]
def anti(ds):
    A=[[0]*9 for _ in range(9)]
    for i in range(9):
        for j in range(i): A[i][j]=rnd(); A[j][i]=-A[i][j]
    return mat([[int(nmod(A[i][j],p)/ds[i]) for j in range(9)] for i in range(9)])
def odd_zero(F):
    """does F have a zero of odd order?  squarefree part test: F = c * square  iff every factor has even multiplicity"""
    c,fac=F.factor_squarefree() if hasattr(F,'factor_squarefree') else F.factor(); return any(m%2 for _,m in fac)
I=mat([[int(i==j) for j in range(9)] for i in range(9)])
def curve(X,K0,K1,ranks):
    """for every node the polynomial f_n(X(u)) det(1-K(u))^(4r) on the line K(u) = K0 + u K1, and det(1-K(u)) at u=0,1"""
    pts=list(range(0,140)); val={n:[] for n in range(2,9)}; dl=[]; out={}
    for u in pts:
        K=K0+K1*nmod(u,p); b=I-K; det=b.det(); g=(I+K)*b.inv(); Y=g*X*g.inv(); dl.append(det)
        for n,r in zip(range(2,9),ranks):
            if r: c=mat([[int(Y[i,j]) for j in range(n)] for i in range(n)]).charpoly(); val[n].append(c[n-2*r]*det**(4*r))
    for n,r in zip(range(2,9),ranks):
        if r:
            m=32*r+1; F=interpolate(pts[:m],val[n][:m]); assert all(F(nmod(x,p))==v for x,v in zip(pts[m:],val[n][m:])); out[n]=F
    return out,dl[:2]
def analyse(lam):
    X,ds,zs=start(lam); ranks=[]
    for n in range(2,9):
        c=mat([[int(X[i,j]) for j in range(n)] for i in range(n)]).charpoly(); ranks.append(max([k for k in range(1,n//2+1) if int(c[n-2*k])],default=0))
    F,_=curve(X,anti(ds),anti(ds),ranks); typ={n:('x' if odd_zero(f) else 'S') for n,f in F.items()}; signs={n:[] for n in F}
    for z in zs:
        assert z*X==X*z; a=anti(ds); g=(I+a)*(I-a).inv()*z; b=(g-I)*(g+I).inv(); F,dl=curve(X,a,b-a,ranks)
        for n,f in F.items():
            if typ[n]=='x': continue
            r=ranks[n-2]; c,fac=f.factor(); h=lambda u:__import__('functools').reduce(lambda A,B:A*B,[q(nmod(u,p))**(m//2) for q,m in fac],nmod(1,p))/dl[u]**(2*r)
            assert all(m%2==0 for _,m in fac); t=h(1)/h(0); assert t in (nmod(1,p),nmod(-1,p)); signs[n].append(1 if t==1 else -1)
    for n in typ:
        if typ[n]=='S' and -1 in signs[n]: typ[n]='o'
    return ranks,typ,signs
def interpolate(xs,vs):
    n=len(xs); c=list(vs)                                                      # Newton
    for j in range(1,n):
        for i in range(n-1,j-1,-1): c[i]=(c[i]-c[i-1])/nmod(xs[i]-xs[i-j],p)
    P=nmod_poly([0],p)
    for i in range(n-1,-1,-1): P=P*nmod_poly([-xs[i],1],p)+nmod_poly([int(c[i])],p)
    return P
EXP={(9,):'S c S c S c S',(7,1,1):'S c S c S c b',(5,3,1):'S c S c S c b',(5,2,2):'S c S c S c S',(4,4,1):'S c S c S S c',(5,1,1,1,1):'S c S c b c b',(3,3,3):'S c S c S c b',(3,3,1,1,1):'S c S c b c b',
 (3,2,2,1,1):'S c S c o c o',(2,2,2,2,1):'S c S S c S -',(3,1,1,1,1,1,1):'S c b c b c b',(2,2,1,1,1,1,1):'S c b c c S -'}
if __name__=='__main__':
    bad=0
    for lam,e in EXP.items():
        ranks,typ,signs=analyse(lam); e=e.split(); got=[typ.get(n,'-') for n in range(2,9)]; ok=all((a=='S')==(b=='S') for a,b in zip(got,e)); bad+=not ok
        t=''
        o=[n for n in typ if typ[n]=='o']
        if len(o)==2: t='  signs at nodes %d and %d: %s'%(o[0],o[1],'always together' if signs[o[0]]==signs[o[1]] else 'independent')
        print('%-22s ranks %s   %s   quiver %s   %s%s'%(lam,ranks,' '.join(got),' '.join(e),'agrees' if ok else 'DIFFERS',t),flush=True)
    print('SO(2r) in the quiver exactly where the top Casimir is the square of a function on the orbit' if not bad else '%d differ'%bad)
