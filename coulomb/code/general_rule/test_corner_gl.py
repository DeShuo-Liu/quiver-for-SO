"""Why the left half of the sl(N) quiver is enough.  X = random matrix of the orbit, in a basis where the invariant form is antidiagonal, p_i(z) = det of the upper left i x i corner of z + X (z + X + X^2/2z for (3,1^(N-3))).
The corners with i <= n sit on isotropic subspaces.  Checked: p_i has s_i non-zero roots (gap i);  p_(N-i)(z) = z^(N-2i) p_i(z);  p_n is a square for so(2n+1);  for so(2n) p_(n-1) = q+ q-, p_n = q-^2 or q+^2.
usage: test_corner_gl.py so 5 12 ;  test_corner_gl.py sp 2 6         (python-flint)"""
import sys,random
from flint import nmod_mat,nmod_poly,nmod
P=(1<<61)-1; random.seed(5)
def rnd(): return random.randrange(1,P)
def I(N): return nmod_mat(N,N,[int(i==j) for i in range(N) for j in range(N)],P)
def group(alg,N):
    """random group element: product of exponentials of an upper and a lower triangular element of the Lie algebra"""
    J=nmod_mat(N,N,[(0 if i+j!=N-1 else (-1 if alg=='sp' and i>=N//2 else 1)) for i in range(N) for j in range(N)],P); Ji=J.inv(); g=I(N)
    for up in (1,0,1):
        A=nmod_mat(N,N,[rnd() if (i<j)==bool(up) and i!=j else 0 for i in range(N) for j in range(N)],P); Y=A-Ji*A.transpose()*J; E=I(N); T=I(N)
        for k in range(1,N): T=T*Y*nmod(pow(k,P-2,P),P); E=E+T
        g=g*E
    assert g.transpose()*J*g==J; return g,J
def element(alg,l):
    N=sum(l); g,J=group(alg,N); X=nmod_mat(N,N,[0]*(N*N),P); e=lambda i:nmod_mat(N,1,[int(i==j) for j in range(N)],P)
    if alg=='sp':
        for a in range(l.count(2)): X=X+e(a)*e(a).transpose()*J*nmod(rnd(),P)
    elif l[0]==2:
        for a in range(l.count(2)//2): u,w=e(2*a),e(2*a+1); X=X+(u*w.transpose()-w*u.transpose())*J*nmod(rnd(),P)
    else: u=e(0); w=e(1)+e(N-2)*nmod(rnd(),P) if N%2==0 or N>5 else e(N//2); X=(u*w.transpose()-w*u.transpose())*J
    return g*X*g.inv(),J
def minors(X,i,three):
    """coefficients of p_i as a polynomial in z, times z^i for (3,1..): det(z^2 + zX + X^2/2)"""
    N=X.nrows(); c=[[X[a,b] for b in range(i)] for a in range(i)]
    if not three: M=nmod_mat(i,i,[-c[a][b] for a in range(i) for b in range(i)],P); return M.charpoly()
    Y=X*X*nmod(pow(2,P-2,P),P); xs=range(1,2*i+2); v=[]
    for x in xs: v.append(nmod_mat(i,i,[nmod(int(a==b)*x*x,P)+c[a][b]*x+Y[a,b] for a in range(i) for b in range(i)],P).det())
    r=nmod_poly([0],P)
    for x,y in zip(xs,v):
        q=nmod_poly([1],P); d=nmod(1,P)
        for w in xs:
            if w!=x: q=q*nmod_poly([-w,1],P); d*=x-w
        r+=q*(y/d)
    return r
def split(p):
    k=0
    while p[k]==0: k+=1
    return k,nmod_poly([p[j] for j in range(k,p.degree()+1)],P)
def square(q):
    g=q.gcd(q.derivative()); return q.degree()==2*g.degree() and g*g*q[q.degree()]*(1/(g[g.degree()]*g[g.degree()]))==q
if __name__=='__main__':
    alg,a,b=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]); tot=0
    for m in range(a,b+1):
        N=m if alg=='so' else 2*m; n=N//2
        L=[(2,)*k+(1,)*(N-2*k) for k in range(1,n+1) if alg=='sp' or k%2==0]+([(3,)+(1,)*(N-3)] if alg=='so' else [])
        for l in L:
            X,J=element(alg,l); three=l[0]==3; lz=list(l)+[0]*(N-len(l)); s=[0]
            for x in lz: s.append(s[-1]+x-1)
            R=(X*X)*X; assert (R==R*0) and (three or X*X==X*X*0) and X.rank()==(2 if three else l.count(2))
            p=[None]+[split(minors(X,i,three)) for i in range(1,N)]
            for i in range(1,n+1): assert p[i][1].degree()==s[i],(l,i,p[i][1].degree(),s[i])
            for i in range(1,N): assert p[i][1]==p[N-i][1]
            if alg=='so' and N%2: assert square(p[n][1])
            if alg=='so' and N%2==0 and n>1:
                assert square(p[n][1]); g=p[n][1].gcd(p[n-1][1]); d=lz[n-1]-1; assert g.degree() in ((s[n-1]-d)//2,(s[n-1]+d)//2),(l,g.degree(),s[n-1],d)
            tot+=1
    print(alg,a,'..',b,':',tot,'orbits, all as stated')
