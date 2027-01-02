"""The moves, for all background fluxes and all orders in t at once.          python3 check_all_fluxes.py [names]
For every move both sides are put into generating functions over the background fluxes, which are compared at random points of a field with 2^61-1 elements (levelsum.py).  True = equal.
Not here: S1 and S5, which are checked as series in t (check_S1.py, check_S5.sh)."""
import sys,time,itertools
from multiprocessing import Pool
import levelsum as L
from levelsum import *
Z=lambda n: [0]*n
def chain(k,s='-'): return [(i,i+1,s) for i in range(k-1)]
q_=lambda z,i: sum(z[i])
# ---------- fugacities of the background
def w1(i): return lambda z,s: (Fr(q_(z,i))/s[i],0,0)                                                     # u1^n
def wz(i): return lambda z,s: (Fr(q_(z,i)>0)/s[i],Fr(q_(z,i)==2)/s[i],0)                                 # u1^n1 u2^n2
def wab(i,j): return lambda z,s: (Fr(q_(z,i)+q_(z,j))/s[i],Fr(q_(z,i)!=q_(z,j))/s[i],0)                  # u1^(a+b) u2^|a-b|
def box(N,i,k): return [(T,r,f+k*(j==i),b) for j,(T,r,f,b) in enumerate(N)]
def so4(N,E,cp,t,U,i):
    """node i sees [n1,n2]; sum over n1 >= |n2| with u1^n1 u2^|n2|"""
    n=len(N); return (2*total(N+[('c',2,0,1)],E+[(i,n,'-')],cp,wz(n),t,U)-total(box(N,i,2)+[('c',1,0,1)],E+[(i,n,'-')],cp[:1],w1(n),t,U))%P
def so6(N,E,i,t,U,more=None,V=()):
    """node i sees the SO(6) flux x; sum over all x with u1^(x2+x3) u2^(x1-x2) u3^(x2-x3), which is u1^(l1-l2) u2^(l2-l3) u3^(l3-l4) for the spinor fluxes l"""
    def go(U,r):
        M=box(N,i,0 if r==3 else 2)+[('c',r,0,1)]; n=len(M)
        def ext(z,s): q=q_(z,-1); k=1/s[-1]; return ({2:k,3:2*k}.get(q,0),k if q==1 else 0,k if q==2 else 0)+(more(z,s) if more else ())
        return total(M,E+[(i,n-1,'-')],[Z(n),[H]*n] if r==3 else [Z(n)],ext,t,list(U)+list(V))
    return (go(U,3)+go(U[::-1],3)-go(U,2))%P
def su4(N,E,i,t,U,more=None,V=()):
    """node i sees the SU(4) flux l1>=l2>=l3>=l4=0"""
    M=box(N,i,1)+[('u',3,0,1)]; n=len(M)
    def ext(z,s): p=q_(z,-1); k=1/s[-1]; return tuple(k if p==j else 0 for j in (1,2,3))+(more(z,s,p*k) if more else ())
    return total(M,E+[(i,n-1,'-')],[Z(n)],ext,t,list(U)+list(V))
SO2,SP1,SO4,SP2,SO6=('d',1,0,0),('c',1,0,0),('d',2,0,0),('c',2,0,0),('d',3,0,0); T6=[SO2,SP1,SO4,SP2]; U_=lambda r,f=0: ('u',r,f,0)
# ---------- the basic moves
def m1(t,U): return so6([SP1],[],0,t,U),su4([U_(1)],[],0,t,U)
def m1p(t,U):
    """2|M+-a|+|M+-n|-4|M|, M=n mod 1   =   |e+-a|+2|e-n|, e=a mod 1"""
    e=lambda z,s: (Fr(q_(z,1))/s[1],Fr(q_(z,2))/s[2],0); return total([SP1,('c',1,0,1),('c',1,0,1)],[(0,1,'='),(0,2,'-')],[[a,b,a] for a in (0,H) for b in (0,H)],e,t,U),total([U_(1),('c',1,0,1),('u',1,0,1)],[(0,1,'-'),(0,2,'=')],[[b,b,a] for a in (0,H) for b in (0,H)],e,t,U)
def m1pp(t,U):
    """|3M+-v|-4|M|, M=v mod 1   =   |e|+|3e-2v|, e integer"""
    return total([SP1,('c',1,0,1)],[(0,1,'>>')],[Z(2),[H,H]],lambda z,s:(2*Fr(q_(z,1))/s[1],0,0),t,U),total([U_(1,1),('u',1,0,1)],[(0,1,'>>')],[Z(2)],w1(1),t,U)
def m2(t,U):
    """Sp(1) with the SO(8) flux n: symmetric under n1-n2 <-> n3-n4 (and n3-n4 <-> n3+n4 is clear)"""
    def g(u,r):
        V=[u[0],u[1],u[2]*u[3]%P,u[3]*u[3]%P]; return total([('c',1,0 if r==4 else 2,0),('c',r,0,1)],[(0,1,'-')],[Z(2),[H,H]] if r==4 else [Z(2)],lambda z,s: tuple(1/s[1] if q_(z,1)==i+1 else 0 for i in range(4)),t,V)
    G=lambda u: (g(u,4)+g([u[0],u[1],u[3],u[2]],4)-g(u,3))%P; u=U+[U[0]*U[1]%P+7]; return G(u),G([u[2],u[1],u[0],u[3]])
def m2p(t,U):
    """|2M+-a|+|M+-n3|+|M+-n4|-4|M|, M=n3 mod 1: symmetric in a, n3+n4, n3-n4"""
    def g(a,b,d,r):
        def ext(z,s): q=q_(z,2); k=1/s[2]; return (Fr(q_(z,1))/s[1],q*k,k if q==1 else 0)
        return total([('c',1,0 if r==2 else 2,0),('c',1,0,1),('c',r,0,1)],[(0,1,'>'),(0,2,'-')],[Z(3),[H,0,H]] if r==2 else [Z(3)],ext,t,[a,b,d])
    G=lambda a,b,d:(g(a,b,d,2)+g(a,d,b,2)-g(a,b,d,1))%P; return G(*U),G(U[1],U[0],U[2])
def m2pp(t,U):
    """F(a,n): |3M+-a|+|M+-n|-4|M|, M=a=n mod 1, is invariant under (a,n) -> ((a-3n)/2,(a+n)/2).  F is even in a and in n, so this says: the values for 3n>=a>=0 follow from those for a>=3n>=0,
    (a,n) -> ((a+3n)/2,(a-n)/2) and ((a-3n)/2,(a+n)/2)"""
    def g(ext,allow): return total([SP1,('c',1,0,1),('c',1,0,1)],[(0,1,'>>'),(0,2,'-')],[Z(3),[H]*3],lambda z,s: ext(Fr(q_(z,1))/s[1],Fr(q_(z,2))/s[2]),t,U[:2],allow)
    I=lambda z: q_(z,1)>=q_(z,2); return g(lambda a,n:(a,n),lambda z:q_(z,2)>=q_(z,1)),(g(lambda a,n:((a+3*n)/2,(a-n)/2),I)+g(lambda a,n:((a-3*n)/2,(a+n)/2),I)-g(lambda a,n:(a/2,a/2),lambda z:q_(z,2)==0))%P
# ---------- the tail T[SO(6)] and triality
def A1(t,U): return so6(T6,chain(4),3,t,U),su4([U_(1),U_(2),U_(3)],chain(3),2,t,U)
def A2(t,U): return total([SO2,SP1,SO4,SO4,('c',1,0,1)],chain(5),[Z(5)],w1(4),t,U),total([U_(1),U_(2),U_(3),('c',1,0,1)],chain(3)+[(2,3,'>')],[Z(4),[H,H,H,0]],w1(3),t,U)
def T1(t,U): return so4([SO2,SP1,SO4,('c',2,1,0),('b',2,0,0),('c',2,1,0)],chain(6),[Z(7)],t,U,5),total(T6+[SO6,SP1,('c',1,0,1),('c',1,0,1)],chain(5)+[(4,5,'-'),(4,6,'-'),(4,7,'-')],[Z(8),[H]*8],wab(6,7),t,U)
def T2(t,U): return so4([SO2,SP1,SO4,SP2,('d',3,2,0),SP2],chain(6),[Z(7)],t,U,5),total(T6+[SO6,SP2,('c',1,0,1),('c',1,0,1)],chain(5)+[(4,5,'-'),(5,6,'='),(4,7,'-')],[Z(8),[H]*8],wab(6,7),t,U)
def T3(t,U): return total([SO2,SP1,SO4,('c',2,2,0),('c',2,2,0),SO4,('c',1,0,1)],chain(7),[Z(7)],w1(6),t,U),total(T6+[SO6,SP1,('c',1,0,1)],chain(5)+[(4,5,'-'),(4,6,'>')],[Z(7),[H]*6+[0]],w1(6),t,U)
def ab(z,s): q=q_(z,6); k=1/s[6]; return (q*k,k if q==1 else 0,0)                                        # u1^z1 u2^z2 with z=(a+b,a-b)
def T4(t,U): return total([SO2,SP1,SO4,SP2,SO6,SO6,('c',2,0,1)],chain(7),[Z(7)],wz(6),t,U),total(T6+[SO6,('c',3,0,0),('c',2,0,1)],chain(5)+[(4,5,'-'),(5,6,'=')],[Z(7),[H]*7,Z(6)+[H],[H]*6+[0]],ab,t,U)
# ---------- the other end
ch=lambda z,s,i: Fr(z[i][0]-z[i][1])/s[i]                                                                # trace of the fluxes of node i, above minus below
def E1(t,U):
    """with the charge of the SO(2) node: w = tr c - e.  The SO(2) node is written as a U(1) node, because its sign matters"""
    V=[U[2]*U[1]%P+3]; return so6([SP2,SP1,U_(1)],[(0,1,'='),(1,2,'-')],0,t,U,lambda z,s:(4*ch(z,s,2),),V),su4([U_(3),U_(1)],[(0,1,'=')],0,t,U,lambda z,s,l:(4*(ch(z,s,0)-ch(z,s,1))-2*l,),V)
def hl(x,t):
    """Hall-Littlewood formula  T_so5(Y;x) = t^(4 y1+2 y2) sum_w w( x^Y / prod_(a>0) (1-x^-a)(1-t^2 x^a) ), a=e1+e2,e1-e2,e1,e2:  the terms (x^(w e1), x^(w e2), coefficient)"""
    out=[]
    for p in ((0,1),(1,0)):
        for s in itertools.product((1,-1),repeat=2):
            y=[x[p[i]] if s[i]>0 else inv(x[p[i]]) for i in (0,1)]; X=[pow(v,12,P) for v in y]; c=1
            for a in (X[0]*X[1]%P,X[0]*inv(X[1])%P,X[0],X[1]): c=c*(1-inv(a))%P*(1-t*t*a)%P
            out.append((y,inv(c)))
    return out
def E23(t,U,triple,wrong=0):
    """E2: [x]-Sp(2)_v-T_so5(v1+v2,v1-v2)          =  [l]-U(4)_k => U(2)_m         with the charges  x1^(tr k) x2^(tr m-tr k)
       E3: [x]-Sp(3)_s=Sp(2)_v-T_so5(v1+v2,v1-v2)   =  [l]-U(5)_k => U(3)_m <= U(1)_e                 x1^(tr k-e) x2^(tr m-tr k-e)        (Sp(2)_v in the second has the vector multiplet of Y=(v1+v2,v1-v2))"""
    x=[U[0]*U[1]%P+11,U[1]*U[2]%P+5]; lhs=0; i=int(triple); N,E=([('c',3,0,0),SP2],[(0,1,'=')]) if triple else ([SP2],[])
    def more(z,s): y=q_(z,i); h=1/s[i]; return (y*h,h if y==1 else 0,({1:2,2:4} if triple else {1:6,2:8}).get(y,0)*h)
    for X,c in hl(x,t):
        def go(W,r):
            M=box(N,0,0 if r==3 else 2)+[('c',r,0,1)]; n=len(M)
            def ext(z,s): q=q_(z,-1); k=1/s[-1]; return ({2:k,3:2*k}.get(q,0),k if q==1 else 0,k if q==2 else 0)+more(z,s)
            a=(0,H) if r==3 else (0,); return total(M,E+[(0,n-1,'-')],[[p,d,p] for p in a for d in (0,H)] if triple else [[p,p] for p in a],ext,t,list(W)+X+[ROOT[0]])
        lhs+=c*(go(U,3)+go(U[::-1],3)-go(U,2))
    def chg(z,s,l): k,m=ch(z,s,0),ch(z,s,1); e=ch(z,s,2) if triple else 0; return (k-e-l,m-k-e+wrong*l)
    return lhs%P,su4([U_(5),U_(3),U_(1)],[(0,1,'>'),(1,2,'<')],0,t,U,chg,x) if triple else su4([U_(4),U_(2)],[(0,1,'>')],0,t,U,chg,x)
def E2(t,U): return E23(t,U,False)
def E3(t,U): return E23(t,U,True)
def control(t,U): return E23(t,U,False,1)
def E2_6(t,U): return so6([SP2,U_(3),U_(2),U_(1)],chain(4),0,t,U),su4([U_(4),U_(2),U_(2)],[(0,1,'-'),(0,2,'-')],0,t,U)
def E2_8(t,U): return so6([SP2,SO6,SP1,SP2,SO4,SP1,SO2],[(0,1,'-'),(1,2,'-'),(1,3,'-'),(3,4,'-'),(4,5,'-'),(5,6,'-')],0,t,U),su4([U_(4),U_(4),U_(2),U_(2)],[(0,1,'-'),(1,2,'-'),(1,3,'-')],0,t,U)
def images(x,M):
    """Hall-Littlewood formula for the tail  Tail_M(z) = SO(2)-Sp(1)-SO(4)-(Sp(2)[2])^(M-5)-[z1,z2], the levels so(2),...,so(M-1) at the flux z of so(M):
       Tail_M(z;x) = t^(4 z1+2 z2) sum_w w( x^z / prod_a (1-x^-a)(1-t^2 x^a) ),  a = e1+-e2, e1+-ek, e2+-ek (k>2), and e1, e2 if M is odd;  the sum is over the images (+-ei,+-ej) of (e1,e2)
       returns (x^(w e1), x^(w e2), the other x_k)"""
    r=M//2
    for i,j in itertools.permutations(range(r),2):
        for p,q in itertools.product((1,-1),repeat=2): yield (x[i] if p>0 else inv(x[i])),(x[j] if q>0 else inv(x[j])),[x[k] for k in range(r) if k not in (i,j)]
def EM(M):
    """[x]-Sp(2)_v-Tail_M(v1+v2,v1-v2)   =   [l]-U(4)-...-U(4) => U(2)  (M odd)   or   [l]-U(4)-...-U(4)-{U(2),U(2)}  (M even), with all charges.   M=5 is E2, M=6 is E4 with charges"""
    r=M//2
    def f(t,U):
        rnd=random.Random(U[0]); x=[rnd.randrange(2,P) for _ in range(r)]; lhs=0
        for a,b,c in images(x,M):
            A,B=pow(a,12,P),pow(b,12,P); co=1
            for al in [A*B,A*inv(B)]+[y*w for y in (A,B) for k in c for w in (pow(k,12,P),inv(pow(k,12,P)))]+([A,B] if M%2 else []): al%=P; co=co*(1-inv(al))%P*(1-t*t*al)%P
            lhs+=inv(co)*so6([SP2],[],0,t,U,lambda z,s:(q_(z,0)/s[0],Fr(q_(z,0)==1)/s[0],Fr({1:6,2:8}.get(q_(z,0),0))/s[0]),[a,b,ROOT[0]])
        k=r-1-(M%2==0); N=[U_(4)]*k+[U_(2)]*(1 if M%2 else 2); E=[(i,i+1,'-') for i in range(k-1)]+([(k-1,k,'>')] if M%2 else [(k-1,k,'-'),(k-1,k+1,'-')])
        def chg(z,s,l): c=[ch(z,s,i) for i in range(len(N))]; return tuple([c[0]-l]+[c[i]-c[i-1] for i in range(1,k)]+([c[k]-c[k-1]] if M%2 else [c[k]+c[k+1]-c[k-1],c[k+1]-c[k]]))
        return lhs%P,su4(N,E,0,t,U,chg,x)
    return f
def E2_6r(t,U):
    """E2 for M=6 with the common reflection of the O nodes of Tail_6   =   the trace of the exchange of the two legs U(2) (one node of type w).  Charges x1,x2.
    Tail_6 with the reflection: formula of images() at the element (x1,1/x1,x2,1/x2,1,-1) of O(6): the roots e1+-e3 together give (1-x1^-2)(1-t^4 x1^2), and the same for e2"""
    x=[U[0]*U[1]%P+11,U[1]*U[2]%P+5]; lhs=0
    for p in ((0,1),(1,0)):
        for s in itertools.product((1,-1),repeat=2):
            a,b=[x[p[i]] if s[i]>0 else inv(x[p[i]]) for i in (0,1)]; A,B=pow(a,12,P),pow(b,12,P); co=1
            for al,k in ((A*B%P,1),(A*inv(B)%P,1),(A*A%P,2),(B*B%P,2)): co=co*(1-inv(al))%P*(1-pow(t,2*k,P)*al)%P
            lhs+=inv(co)*so6([SP2],[],0,t,U,lambda z,s:(q_(z,0)/s[0],Fr(q_(z,0)==1)/s[0],Fr({1:6,2:8}.get(q_(z,0),0))/s[0]),[a,b,ROOT[0]])
    return lhs%P,su4([U_(4),('w',2,0,0)],[(0,1,'-')],0,t,U,lambda z,s,l: (ch(z,s,0)-l,2*ch(z,s,1)-ch(z,s,0)),x)
def T6r(t,U):
    """the formula for Tail_6 with the reflection, at x = exp(eps a), against SO(2)-Sp(1)-SO(4)-Sp(2)[2]-[z] with the reflection"""
    a=(U[0]*3%P,U[1]*5%P); l=total([('c',1,4,0),('r',1,0,0),('c',2,4,0),('c',2,0,1)],[(0,1,'-'),(1,2,'-'),(2,3,'-')],[Z(4)],wz(3),t,U)*inv(1+t*t)%P; tot=[0]*ORDER[0]
    for p in ((0,1),(1,0)):
        for s in itertools.product((1,-1),repeat=2):
            b=[s[0]*a[p[0]],s[1]*a[p[1]]]; c=[1]+[0]*(ORDER[0]-1)
            for r,k in ((b[0]+b[1],1),(b[0]-b[1],1),(2*b[0],2),(2*b[1],2)): c=smul(smul(c,[-x%P for x in sexp(-r%P)[1:]]+[0]),[(int(i==0)-pow(t,2*k,P)*x)%P for i,x in enumerate(sexp(r%P))])
            def ext(z,s_): q=q_(z,0); k=1/s_[0]; return ((k if q else 0,k if q==2 else 0,{1:4*k,2:6*k}.get(q,0)),[(k if q else 0,b[0]),(k if q==2 else 0,b[1])])
            tot=sadd(tot,smul(sinv(c),series_total([('c',2,0,1)],[],[[0]],ext,t,U[:2]+[ROOT[0]])))
    assert tot[:4]==[0]*4; return l,tot[4]
# ---------- exchange of two NS5 branes, and fusion
def W(N):
    def f(t,U):
        """U(N) with the 2N flavours l1>=...>=l_2N=0, z^(tr m): invariant under tr m -> sum l - tr m"""
        r=2*N-1; u=[pow(U[0],i+2,P)+i for i in range(r)]; z=U[1]
        def g(y,c): return total([U_(N,1),('u',r,0,1)],[(0,1,'-')],[Z(2)],lambda st,s: (ch(st,s,0),Fr(c*q_(st,1))/s[1])+tuple(1/s[1] if q_(st,1)==i+1 else 0 for i in range(r)),t,[y,z]+u)
        return g(z,0),g(inv(z),1)
    return f
W1,W2,W3,W4=W(1),W(2),W(3),W(4)
def legs(k):
    """two legs [a]-Sp(1)[2]-...-SO(2), [b]-..., integer fluxes, a and b in Z/2 with any classes"""
    l=[('c',1,0,1)]+[('c',1,2,0)]*k+[SO2]; n=len(l); E=[(0,1,'>')]+[(i,i+1,'-') for i in range(1,n-1)]; E+=[(i+n,j+n,s) for i,j,s in E]+[(0,n,'0')]; c=Z(n-1); return l+l,E,[[p]+c+[q]+c for p in (0,H) for q in (0,H)],wab(0,n)
def F6(t,U): return so4([U_(1),U_(2),U_(3),SP2],chain(4),[Z(5),[H]*5],t,U,3),total(*legs(3),t,U)
def F6c(t,U):
    """F6 with the charges x1^(tr g) x2^(h+tr f-tr g) x3^(h-tr f).  Leg with flux a: sum over u1,u2,u3 and Sp(1)_m of x1^u1 x2^u2 x3^u3 t^(|m+-(u1+u2)/2|+|m+-(u1-u2)/2|+|m+-(a+u3)/2|+|m+-(a-u3)/2|-4|m|).
    Both sides are summed over all r1,r2 (both integer or both half-odd, any signs) with u^(r1+r2) v^(r1-r2); for the left side this is a sum over the eight Weyl chambers"""
    u,v=U[0],U[1]; x=[U[2],U[0]*U[2]%P+3,U[1]*U[2]%P+4]; N=[U_(1),U_(2),U_(3)]; lhs=0
    def g(k,f):
        """k=0: r1>=r2>=0, 1: (r,0), 2: (r,r), 3: 0;  f: (r1,r2) -> image under the Weyl group"""
        M=N+([SP2,('c',2,0,1)] if k==0 else [('c',2,2,0),('c',1,0,1)] if k==1 else [SP2,('c',1,0,1)] if k==2 else [('c',2,4,0)]); cp=[Z(5),[H]*5] if k in (0,2) else [Z(len(M))]
        def ext(z,s):
            q=q_(z,4) if k<3 else 0; h=1/s[4] if k<3 else 0; r=f(h if q else 0,h if q==2 or (q and k==2) else 0); T=[ch(z,s,i) for i in range(3)]; return (r[0]+r[1],r[0]-r[1],T[1],T[0]+T[2]-T[1],T[0]-T[2])
        return total(M,chain(3)+[(2,3,'-')]+([(3,4,'=' if k==2 else '-')] if k<3 else []),cp,ext,t,[u,v]+x)
    for a in (1,-1):
        for b in (1,-1): lhs+=g(0,lambda p,q:(a*p,b*q))+g(0,lambda p,q:(a*q,b*p))-g(2,lambda p,q:(a*p,b*q))
        lhs-=g(1,lambda p,q:(a*p,0))+g(1,lambda p,q:(0,a*p))
    lhs+=g(3,lambda p,q:(0,0))
    def leg(w):
        def ext(z,s): a,b,c,d=[ch(z,s,i) for i in (1,2,3,4)]; return (a+b,a-b,c-d,c+d)                       # u1,u2,u3 and the flux of the leg
        return total([SP1,U_(1),U_(1),('u',1,0,2),('u',1,0,2)],[(0,i,'-') for i in (1,2,3,4)],[Z(5),[H]*5],ext,t,x+[w])*inv(1-t*t)%P
    return lhs%P,leg(u)*leg(v)%P
def hls(a,t):
    """the formula hl at x = exp(eps a), as power series in eps: (a_w1, a_w2, coefficient times eps^4)"""
    out=[]
    for p in ((0,1),(1,0)):
        for s in itertools.product((1,-1),repeat=2):
            b=[s[0]*a[p[0]],s[1]*a[p[1]]]; c=[1]+[0]*(ORDER[0]-1)
            for r in (b[0]+b[1],b[0]-b[1],b[0],b[1]): c=smul(smul(c,[-x%P for x in sexp(-r%P)[1:]]+[0]),[(int(i==0)-t*t*x)%P for i,x in enumerate(sexp(r%P))])
            out.append((b,sinv(c)))
    return out
def tail(M):
    """the formula of images() at x=1 against the sum over the fluxes of Tail_M"""
    def f(t,U):
        r=M//2; rnd=random.Random(U[0]); a=[rnd.randrange(2,P) for _ in range(r)]; n=4*(r-1)-2+2*(M%2); save=ORDER[0]; ORDER[0]=n+1; tot=[0]*(n+1)          # n roots, so a pole of order n at x=1
        for i,j in itertools.permutations(range(r),2):
            for p,q in itertools.product((1,-1),repeat=2):
                b=(p*a[i],q*a[j]); c=[1]+[0]*n
                for l in [b[0]+b[1],b[0]-b[1]]+[y+e*a[k] for y in b for k in range(r) if k not in (i,j) for e in (1,-1)]+(list(b) if M%2 else []): c=smul(smul(c,[-x%P for x in sexp(-l%P)[1:]]+[0]),[(int(h==0)-t*t*x)%P for h,x in enumerate(sexp(l%P))])
                def ext(z,s): q=q_(z,0); k=1/s[0]; return ((k if q else 0,k if q==2 else 0,{1:4*k,2:6*k}.get(q,0)),[(k if q else 0,b[0]),(k if q==2 else 0,b[1])])
                tot=sadd(tot,smul(sinv(c),series_total([('c',2,0,1)],[],[[0]] if M>5 else [[0],[H]],ext,t,U[:2]+[ROOT[0]])))
        ORDER[0]=save; assert tot[:n]==[0]*n; return total([SO2,SP1,SO4]+[('c',2,2,0)]*(M-5)+[('c',2,0,1)],chain(M-1),[Z(M-1)] if M>5 else [Z(4),[H]*4],wz(M-2),t,U),tot[n]
    return f
def F5(t,U):
    def lhs(bx,r):
        tot=[0]*ORDER[0]
        for b,c in hls((U[0]*3%P,U[1]*5%P),t):
            def ext(z,s): q=q_(z,0); h=1/s[0]; n=q_(z,1); k=1/s[1]; return ((k if n else 0,k if n==2 else 0,{1:6*h,2:8*h}.get(q,0)),[(q*h,b[0]),(h if q==1 else 0,b[1])])
            tot=sadd(tot,smul(c,series_total([('c',2,bx,0),('c',r,0,1)],[(0,1,'-')],[Z(2),[H,H]] if r==2 else [Z(2)],ext,t,U[:2]+[ROOT[0]])))
        assert tot[:4]==[0]*4; return tot[4]
    return (2*lhs(0,2)-lhs(2,1))%P,total(*legs(2),t,U)
# ---------- the identities for single orbits
def S2(t,U):
    cp=[Z(3),[H,H,0]]; E=[(0,1,'-'),(0,2,'>')]; a=total([SP2,SO2,('c',2,0,1)],E,cp,wz(2),t,U); b=total([('c',2,4,0),SO2,('c',1,0,1)],E,cp,w1(2),t,U)
    return (2*a-b)%P,total([SO4,SO2,('c',1,0,1),('c',1,0,1)],[(0,1,'-'),(0,2,'-'),(0,3,'-')],[Z(4),[H]*4],wab(2,3),t,U)
def S3(t,U): return total([SO4,SP1,SO2,('c',1,0,1)],[(0,1,'='),(1,2,'-'),(0,3,'-')],[Z(4),[H]*4],w1(3),t,U),total([U_(3,2),('u',2,0,2)],[(0,1,'>')],[Z(2)],lambda z,s: (Fr((z[1][0]==1)+(z[1][1]==1))/s[1]/2,0,0),t,U)*inv(1-t*t)%P
def S4(t,U):
    R=lambda bx,r: total([U_(3),('c',2,bx,0),('c',r,0,1)],[(0,1,'>'),(1,2,'-')],[[f,0,0] for f in (0,H)],wz(2) if r==2 else w1(2),t,U)
    return total([SO4,SP1,SO4,('c',1,0,1),('c',1,0,1)],[(0,1,'>'),(2,1,'>'),(0,3,'-'),(2,4,'-')],[[a,0,a,a,a] for a in (0,H)],wab(3,4),t,U),(2*R(0,2)-R(2,1))%P
def S6(t,U):
    tot=[0]*ORDER[0]
    for b,c in hls((U[0]*3%P,U[1]*5%P),t):
        for d,f in hls((U[0]*7%P,U[1]*2%P),t):
            def ext(z,s):
                m,a,g=[bool(sum(x)) for x in z]; k=1/s[0]; h=[k*x for x in (m or a,m and a,m or g,m and g)]; return ((k*(a+g),k*(a!=g),4*h[0]+2*h[1]+4*h[2]+2*h[3]),list(zip(h,b+d)))
            tot=sadd(tot,smul(smul(c,f),series_total([SP1,('c',1,0,1),('c',1,0,1)],[(0,1,'0'),(0,2,'0')],[Z(3),[H]*3],ext,t,U[:2]+[ROOT[0]])))
    assert tot[:8]==[0]*8; return so4([('b',1,0,0),('c',2,1,0),SO6,SP1,SP2],[(0,1,'-'),(1,2,'-'),(2,3,'-'),(2,4,'-')],[Z(6)],t,U,4),tot[8]
# ---------- with the common reflection of the O nodes: the two classes of the new fluxes come with opposite signs
def sg(N,E,ext,t,U): n=len(N); f=lambda c: total(N,E,c,ext,t,U); return (f([Z(n),[H]*n])-f([Z(n-1)+[H],[H]*(n-1)+[0]]))%P
def rw(i,c): return lambda z,s: (2*Fr(q_(z,i))/s[i],c*Fr(q_(z,i))/s[i])
def A2r(t,U): V=[U[0],ROOT[0]]; return total([SO2,SP1,('d',2,2,0),('r',1,0,0),('c',1,0,1)],chain(4)+[(3,4,'<')],[Z(5),Z(4)+[H]],rw(4,4),t,V),sg([U_(1),U_(2),U_(3),('c',1,0,1)],chain(3)+[(2,3,'=')],rw(3,0),t,V)
def T3r(t,U): V=[U[0],ROOT[0]]; return total([SO2,SP1,SO4,('c',2,2,0),('c',2,4,0),('r',1,0,0),('c',1,0,1)],chain(6)+[(5,6,'<')],[Z(7),Z(6)+[H]],rw(6,4),t,V),sg(T6+[SO6,SP1,('c',1,0,1)],chain(5)+[(4,5,'-'),(4,6,'=')],rw(6,0),t,V)
def T4r(t,U):
    V=[U[0],U[1],ROOT[0]]; e=lambda z,s: (Fr(q_(z,6)>0)/s[6],Fr(q_(z,6)==2)/s[6],2*Fr(q_(z,6))/s[6])
    return total([SO2,SP1,SO4,SP2,('d',3,2,0),('r',2,0,0),('c',2,0,1)],chain(7),[Z(7)],e,t,V),sg(T6+[SO6,('c',3,0,0),('c',2,0,1)],chain(5)+[(4,5,'-'),(5,6,'=')],ab,t,V)
def T5r(t,U):
    """O(2)-Sp(1)-O(4)-[Sp(2)_Y] with the common reflection, Y integer   =   (-1)^(y1+y2) times the Hall-Littlewood formula at x=(-1,-1).
    The factor x^Y=(-1)^(y1+y2) of the formula cancels the sign.  Y=(v1+v2,v1-v2): v integer for y1+y2 even, v half-odd for y1+y2 odd"""
    l=total([('c',1,4,0),('r',1,0,0),('c',2,0,1)],[(0,1,'-'),(1,2,'-')],[Z(3)],lambda z,s: (Fr(q_(z,2)>0)/s[2],Fr(q_(z,2)==2)/s[2],2*Fr(q_(z,2))/s[2]),t,U[:2]+[ROOT[0]])*inv(1+t*t)%P; a=(U[0]*3%P,U[1]*5%P); tot=[0]*ORDER[0]
    for p in ((0,1),(1,0)):
        for s in itertools.product((1,-1),repeat=2):
            b=[s[0]*a[p[0]],s[1]*a[p[1]]]; c=[1]+[0]*(ORDER[0]-1)
            for r,e0 in ((b[0]+b[1],1),(b[0]-b[1],1),(b[0],-1),(b[1],-1)):
                m=sexp(-r%P); c=smul(c,[-x%P for x in m[1:]]+[0]) if e0==1 else smul(c,[(int(i==0)+x)%P for i,x in enumerate(m)]); c=smul(c,[(int(i==0)-e0*t*t*x)%P for i,x in enumerate(sexp(r%P))])
            c=sinv(c)
            def ext(z,s_): q=q_(z,0); k=1/s_[0]; y1,y2=(q*k,k if q==1 else 0); return ((y1,y2,4*y1+2*y2),[(y1,b[0]),(y2,b[1])])
            tot=sadd(tot,smul(c,series_total([('c',2,0,1)],[],[[0],[H]],ext,t,U[:2]+[ROOT[0]])))
    assert tot[:2]==[0]*2; return l,tot[2]
NAMES=[('1',m1),("1'",m1p),("1''",m1pp),('2',m2),("2'",m2p),("2''",m2pp),('A1',A1),('A2',A2),('T1',T1),('T2',T2),('T3',T3),('T4',T4),('E1',E1)]+[('E2, M=%d'%M,EM(M)) for M in range(5,11)]+[('E2, M=6, fluxes only',E2_6),('E2, M=8, fluxes only',E2_8),('E3',E3)]
NAMES+=[('Tail_%d'%M,tail(M)) for M in range(5,11)]+[('W for U(%d)'%N,f) for N,f in ((1,W1),(2,W2),(3,W3),(4,W4))]+[('F5',F5),('F6',F6),('F6 with charges',F6c),('S2',S2),('S3',S3),('S4',S4),('S6',S6)]
NAMES+=[('A2 reflected',A2r),('T3 reflected',T3r),('T4 reflected',T4r),('Tail_5 reflected',T5r),('Tail_6 reflected',T6r),('E2, M=6, reflected',E2_6r),('E2, M=5, wrong charge (must be False)',control)]
SLOW=['E2, M=10','E2, M=9','E2, M=8','F6 with charges','E2, M=8, fluxes only','T4 reflected','T3 reflected','T4','Tail_10']; ONE=SLOW[:5]+['E2, M=7','E3','S6']                    # one random point for the slow ones
def job(n): t0=time.time(); return n,equal(dict(NAMES)[n],1 if n in ONE else 2),1 if n in ONE else 2,time.time()-t0
if __name__=='__main__':
    todo=sys.argv[1:] or [n for n,_ in NAMES if n!='E2, M=10']                                           # M=10 takes a minute
    with Pool() as p:
        for n,ok,k,s in p.imap(job,sorted(todo,key=lambda n:SLOW.index(n) if n in SLOW else 99),1): print('%-40s %-5s  (%d random point%s, %.1f s)'%(n,ok,k,'s' if k>1 else '',s),flush=True)
