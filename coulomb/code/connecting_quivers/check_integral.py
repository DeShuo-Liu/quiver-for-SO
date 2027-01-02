"""Both quivers of (2^(2k),1^(N-4k)) of so(N) expand one integral over Sp(k):   I = int_Sp(k) dmu(y) h(y)^N,   h(y) = prod 1/((1-t y_i)(1-t/y_i)),   dmu = Haar measure times PE[-t^2 adjoint].
T_l: Hall-Littlewood function of U(n), T_l(x) = t^(sum_(i<j) l_i-l_j) sum_w w( x^l / prod_(i<j) (1-x_j/x_i)(1-t^2 x_i/x_j) );  T_z: the same for Sp(k), z = fluxes of a node SO(2k+1).
All numbers are compared at t=0.25 in double precision.  The integrals are sums over a grid on the torus, which converge like t^(size of the grid)."""
import numpy as np,itertools,math,sys
t=0.25; q=t*t
def grid(k,M):
    ax=[np.exp(2j*np.pi*(np.arange(M)+s)/M) for s in (0.137,0.391,0.683,0.871)[:k]]; G=np.meshgrid(*ax,indexing='ij'); return [g.ravel() for g in G]
def TU(l,x):
    """Hall-Littlewood function of U(n) at the points x (list of n arrays), by recursion over subsets"""
    n=len(x); f=[[None]*n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            if i!=j: f[i][j]=1/((1-x[j]/x[i])*(1-q*x[i]/x[j]))
    S={0:np.ones_like(x[0])}
    for m in range(1,n+1):                                                       # m variables get the last m parts
        N={}
        for A in itertools.combinations(range(n),m):
            a=sum(1<<i for i in A); s=0
            for i in A:
                p=S[a^(1<<i)]*x[i]**l[n-m]
                for j in A:
                    if j!=i: p=p*f[i][j]
                s=s+p
            N[a]=s
        S=N
    return t**sum(l[i]-l[j] for i in range(n) for j in range(i+1,n))*S[(1<<n)-1]
def TS(z,y):
    """Hall-Littlewood function of Sp(k): flux z of SO(2k+1)"""
    k=len(y); s=0
    for p in itertools.permutations(range(k)):
        for e in itertools.product((1,-1),repeat=k):
            u=[y[p[i]]**e[i] for i in range(k)]; d=1
            for i in range(k):
                d=d*(1-u[i]**-2)*(1-q*u[i]**2)
                for j in range(i+1,k): d=d*(1-u[j]/u[i])*(1-1/(u[i]*u[j]))*(1-q*u[i]/u[j])*(1-q*u[i]*u[j])
            m=1
            for i in range(k): m=m*u[i]**z[i]
            s=s+m/d
    return t**dB(z)*s
def dB(z): return sum(z)+sum(abs(a-b)+abs(a+b) for a,b in itertools.combinations(z,2))
def PB(z):
    """Casimir factor of SO(2k+1)"""
    f=1; z=[abs(a) for a in z]
    for v in set(z):
        for d in range(1,z.count(v)+1): f/=1-t**(4*d if v==0 else 2*d)
    return f
def PU(l):
    f=1
    for v in set(l):
        for d in range(1,l.count(v)+1): f/=1-t**(2*d)
    return f
def h(y): r=1; return math.prod([1/((1-t*a)*(1-t/a)) for a in y])
def dmu_sp(y):
    k=len(y); m=(1-q)**k/(2**k*math.factorial(k))
    for i in range(k):
        m=m*(1-y[i]**2)*(1-y[i]**-2)*(1-q*y[i]**2)*(1-q*y[i]**-2)
        for j in range(i+1,k):
            for a in (y[i]*y[j],y[i]/y[j]): m=m*(1-a)*(1-1/a)*(1-q*a)*(1-q/a)
    return m
pairs=lambda y: [b for a in y for b in (a,1/a)]
def parts(n,lo,hi): return [tuple(c) for c in itertools.combinations_with_replacement(range(hi,lo-1,-1),n)]
def leg(l,k,R=16):
    """one leg of the fork: U(k) with the flavour fluxes l"""
    s=0; c=round(sum(l)/len(l))
    for a in parts(k,c-R,c+R): s+=t**(sum(abs(x-b) for x in l for b in a)-2*sum(x-y for x,y in itertools.combinations(a,2)))*PU(a)
    return s
def double(l,k,R=26):
    """the last node of rule 2 for odd N: sum_c t^(|2 l_i-c_j| - 2|c_i-c_j|)"""
    s=0; m=round(2*sum(l)/len(l))
    for c in parts(k,m-R,m+R): s+=t**(sum(abs(2*x-b) for x in l for b in c)-2*sum(x-y for x,y in itertools.combinations(c,2)))*PU(c)
    return s
def vD(z): return 2*sum(abs(a-b)+abs(a+b) for a,b in itertools.combinations(z,2))
def PD(z):
    """Casimir factor of SO(2r), summed over the two signs of the last flux"""
    f=1
    for v in set(z):
        c=z.count(v)
        if v==0: f/=math.prod(1-t**(4*d) for d in range(1,c))*(1-t**(2*c))
        else: f/=math.prod(1-t**(2*d) for d in range(1,c+1))
    return f*(1 if 0 in z else 2)
def left(k,z,R):
    """left part of the chain of rule 1, SO(2)-Sp(1)-SO(4)-Sp(2)-...-SO(2k), joined to the flux z of SO(2k+1)"""
    F={(w,):PD((w,)) for w in range(R+1)}; A=lambda a,b: t**sum(abs(x+y)+abs(x-y) for x in a for y in b)
    for r in range(1,k):
        G={m:sum(f*A(m,w) for w,f in F.items())*t**(-2*sum(abs(a-b)+abs(a+b) for a,b in itertools.combinations(m,2))-4*sum(m))*PB(m) for m in parts(r,0,R)}
        F={w:sum(f*A(m,w) for m,f in G.items())*t**-vD(w)*PD(w) for w in parts(r+1,0,R)}
    return sum(f*A(w,z) for w,f in F.items())
def show(name,A,B,eps=1e-9): print('%-50s %s   %.12g  %.12g'%(name,'equal' if abs(A-B)<eps*max(abs(B),1e-3) else 'DIFFERENT',complex(A).real,complex(B).real),flush=True)
if __name__=='__main__':
    y3=[np.array([np.exp(0.7j)]),np.array([np.exp(1.9j)]),np.array([np.exp(2.6j)])]
    print("1. one chain step is one factor h:  h(y) T_z(y) = sum_z' t^(sum |z_i+-z'_j|) V(z') T_z'(y)")
    for k,Z,R in ((1,[(0,),(1,),(3,)],30),(2,[(0,0),(1,0),(2,1)],22),(3,[(0,0,0),(1,0,0),(1,1,0)],20)):
        y=y3[:k]
        for z in Z: show('  Sp(%d) z=%s'%(k,z),sum(t**(sum(abs(a+b)+abs(a-b) for a in z for b in w)-2*dB(w))*PB(w)*TS(w,y)[0] for w in parts(k,0,R)),(h(y)*TS(z,y))[0])
    print('2. the left end of the chain:  int_Sp(k) dmu T_z h^(2k+1) = SO(2)-Sp(1)-...-SO(2k)-[z]')
    for k,Z,M,R in ((1,[(0,),(2,)],40,30),(2,[(0,0),(1,0),(2,1)],36,20),(3,[(0,0,0),(1,0,0),(1,1,0)],30,12)):
        y=grid(k,M); mu=dmu_sp(y)*h(y)**(2*k+1)
        for z in Z: show('  Sp(%d) z=%s'%(k,z),left(k,z,R),(mu*TS(z,y)).mean(),1e-6 if k==3 else 1e-9)
    print("3. one unitary step is a factor h^2:  h(y)^2 T_l(y) = sum_l' t^(sum |l_i-l'_j|) V(l') T_l'(y)   on Sp(k) in U(2k)")
    for k,L,R in ((1,[(0,0),(1,0),(3,-1)],20),(2,[(0,0,0,0),(1,0,0,0)],13)):
        y=y3[:k]; x=pairs(y)
        for l in L: show('  U(%d) l=%s'%(2*k,l),sum(t**(sum(abs(a-b) for a in l for b in m)-2*sum(a-b for a,b in itertools.combinations(m,2)))*PU(m)*TU(m,x)[0] for m in parts(2*k,-R,R+1)),(h(y)**2*TU(l,x))[0],1e-6 if k==2 else 1e-9)
    print('4. from U(4) to Sp(2):  T_l(y) = sum_z K(l,z) V(z) T_z(y),  K = t^(sum |x_i+-(z1+z2)/2| + |x_i+-(z1-z2)/2|)')
    for l in [(0,0,0,0),(1,0,0,0),(1,1,0,0),(2,1,0,0),(3,1,1,0),(2,2,-1,-1)]:
        X=[(l[0]+l[1]-l[2]-l[3])/2,(l[0]-l[1]+l[2]-l[3])/2,(l[0]-l[1]-l[2]+l[3])/2]
        show('  l=%s'%(l,),sum(t**(sum(abs(a+b)+abs(a-b) for a in X for b in ((z[0]+z[1])/2,(z[0]-z[1])/2))-2*dB(z))*PB(z)*TS(z,y3[:2])[0] for z in parts(2,0,30) if (sum(z)-sum(l))%2==0),TU(l,pairs(y3[:2]))[0])
    print('5. right end of the unitary quiver:  int_Sp(k) dmu T_l h^4 = two legs U(k) (fork),   int_Sp(k) dmu T_l h^3 = one node U(k) with a double edge')
    for k,L,M in ((1,[(0,0),(1,0),(2,-1)],40),(2,[(0,0,0,0),(1,0,0,0),(1,1,0,0),(2,1,0,-1)],36),(3,[(0,)*6,(1,0,0,0,0,0),(1,1,0,0,0,0),(1,1,1,0,0,0),(2,1,0,0,0,-1)],30),(4,[(0,)*8,(1,0,0,0,0,0,0,0),(1,1,0,0,0,0,0,0)],26)):
        y=grid(k,M); x=pairs(y); mu=dmu_sp(y); H=h(y)
        for l in L:
            T=mu*TU(l,x); show('  k=%d l=%s  h^4'%(k,l),(T*H**4).mean(),leg(l,k,14 if k<4 else 9)**2,1e-9 if k<4 else 1e-7); show('  k=%d l=%s  h^3'%(k,l),(T*H**3).mean(),double(l,k,24 if k<4 else 14),1e-9 if k<4 else 1e-7)
