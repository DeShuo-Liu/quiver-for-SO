"""Where the ranks, node types and flavours of the SO/Sp chains come from.  X = generic element of the orbit, X_n = its upper left n x n block.
  node n (n=2..6) has rank r_n = half the number of non-zero eigenvalues of X_n
  SO(2r_n) if the product f_n of these eigenvalues (up to sign the top Casimir of the block) is the square of a function on the orbit,
  O(2r_n) if it is a square only on a covering, Sp(r_n) or SO(2r_n+1) if it is not a square
Exact arithmetic over a finite field.  The square test is as in ../so9_all_orbits/nodetypes.py: along a random curve g(u) X g(u)^-1 every zero of f_n must have
even order.  Then the square root is followed from X back to X along curves that end in SO(7) at an element of the centraliser that reverses two odd
Jordan blocks: if its sign changes it is a function on a covering only.   S = square on the orbit, o = on a covering only, x = not a square.
One random matrix per orbit: a test, not a proof.   Needs python-flint."""
import random,functools
from flint import nmod_poly,nmod_mat,nmod
p=(1<<61)-1; rng=random.Random(8); N=7
def mat(M): return nmod_mat(len(M),len(M[0]),[int(x)%p for r in M for x in r],p)
def rnd(): return rng.randrange(p)
def start(lam):
    J=[[0]*N for _ in range(N)]; G=[[0]*N for _ in range(N)]; q=0; i=0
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
    pos=[]; q=0
    for a in lam:
        if a%2: pos.append(range(q,q+a))
        q+=a
    zs=[S.inv()*mat([[(0 if i!=j else -1 if (i in A or i in B_) else 1) for j in range(N)] for i in range(N)])*S for x,A in enumerate(pos) for B_ in pos[:x]]
    B=[[int(i==j) for j in range(N)] for i in range(N)]; col=[mat([[B[i][j]] for i in range(N)]) for j in range(N)]; ds=[]
    for j in range(N):                                                         # orthogonal basis (Gram-Schmidt)
        for k in range(j): col[j]=col[j]-col[k]*((col[k].transpose()*G*col[j])[0,0]/ds[k])
        ds.append((col[j].transpose()*G*col[j])[0,0])
    C=mat([[int(col[j][i,0]) for j in range(N)] for i in range(N)]); return C.inv()*X*C,ds,[C.inv()*z*C for z in zs]
def anti(ds):
    A=[[0]*N for _ in range(N)]
    for i in range(N):
        for j in range(i): A[i][j]=rnd(); A[j][i]=-A[i][j]
    return mat([[int(nmod(A[i][j],p)/ds[i]) for j in range(N)] for i in range(N)])
I=mat([[int(i==j) for j in range(N)] for i in range(N)])
def block(Y,n): return mat([[int(Y[i,j]) for j in range(n)] for i in range(n)])
def interpolate(xs,vs):
    n=len(xs); q=list(vs)
    for j in range(1,n):
        for i in range(n-1,j-1,-1): q[i]=(q[i]-q[i-1])/nmod(xs[i]-xs[i-j],p)
    P=nmod_poly([0],p)
    for i in range(n-1,-1,-1): P=P*nmod_poly([-xs[i],1],p)+nmod_poly([int(q[i])],p)
    return P
def curve(X,K0,K1,ranks):
    val={n:[] for n in range(2,N)}; dl=[]; out={}; pts=list(range(140))
    for u in pts:
        K=K0+K1*nmod(u,p); b=I-K; det=b.det(); g=(I+K)*b.inv(); Y=g*X*g.inv(); dl.append(det)
        for n in ranks:
            r=ranks[n]
            if r: val[n].append(block(Y,n).charpoly()[n-2*r]*det**(4*r))
    for n in ranks:
        r=ranks[n]
        if r: m=32*r+1; F=interpolate(pts[:m],val[n][:m]); assert all(F(nmod(x,p))==v for x,v in zip(pts[m:],val[n][m:])); out[n]=F
    return out,dl[:2]
def analyse(lam):
    X,ds,zs=start(lam); ranks={}
    for n in range(2,N):
        q=block(X,n).charpoly(); ranks[n]=max([k for k in range(1,n//2+1) if int(q[n-2*k])],default=0)
    F,_=curve(X,anti(ds),anti(ds),ranks); typ={n:('x' if any(m%2 for _,m in f.factor()[1]) else 'S') for n,f in F.items()}; signs={n:[] for n in F}
    for z in zs:
        assert z*X==X*z; a=anti(ds); g=(I+a)*(I-a).inv()*z; b=(g-I)*(g+I).inv(); F,dl=curve(X,a,b-a,ranks)
        for n,f in F.items():
            if typ[n]=='x': continue
            r=ranks[n]; fac=f.factor()[1]; assert all(m%2==0 for _,m in fac)
            h=lambda u:functools.reduce(lambda A,B:A*B,[q(nmod(u,p))**(m//2) for q,m in fac],nmod(1,p))/dl[u]**(2*r)
            t=h(1)/h(0); assert t in (nmod(1,p),nmod(-1,p)); signs[n].append(1 if t==1 else -1)
    for n in typ:
        if typ[n]=='S' and -1 in signs[n]: typ[n]='o'
    return ranks,typ,signs
if __name__=='__main__':
    from so7_all import TABLE,show
    from jm import special
    for lam,name,q,e,opt in TABLE:
        if not name.startswith('chain'): continue                             # the b_n chain and the unitary quivers are not of this kind
        ranks,typ,signs=analyse(lam); com=opt.get('common',())
        want=[('o' if i in com else 'S') if T=='d' else 'x' for i,(T,r,f) in enumerate(q)]; got=[typ.get(n,'-') for n in range(2,N)]; rk=[ranks[n] for n in range(2,N)]
        want+=['-']*(5-len(want)); r0=[r for _,r,_ in q]+[0]*(5-len(q))
        # O(2r)[f] has the monopole formula of Sp(r)[f+4], and with one more half-hyper on each neighbouring Sp that of SO(2r+1)[f+2]:
        # a single 'o' may be drawn in any of these ways, two that always change sign together may not
        o=[n for n in typ if typ[n]=='o']; tied=len(o)==2 and signs[o[0]]==signs[o[1]]
        ok=rk==r0 and all((a==z) or (a=='o' and z=='x' and not tied) for a,z in zip(got,want))
        t=''
        if len(o)==2: t='  signs at nodes %d and %d: %s'%(o[0],o[1],'always together' if signs[o[0]]==signs[o[1]] else 'independent')
        print('%-9s %-11s ranks of X_2..X_6 %s  types %s   quiver %-58s %s%s'%(''.join(map(str,lam)),'special' if special('so',lam) else 'NOT special',rk,' '.join(got),show(q,e),'agrees' if ok else 'DIFFERS',t),flush=True)
