"""The double edge Sp(1) => SO(2) of the (2^2,1^5) quiver is a fold.  Replace it by two SO(2) legs with ordinary edges:
    SO(2) - Sp(1)[1] - SO(3) - Sp(1)[1] <= Sp(1) - (SO(2), SO(2)).     Lattice: integers, plus the copy with T, a, b half-odd (T = flux of the long Sp(1)).
The Coulomb branch is then the minimal orbit of so(10)."""
from so9_all import *
def run(K):
    H=[0]*(K+1); D=K+1
    L=range(-2*D,2*D+1)
    mul=lambda A,B_:[sum(A[i]*B_[n-i] for i in range(n+1)) for n in range(2*K+1)]
    geo=lambda *d:[int(x) for x in series([2*k for k in d],[],2*K)]        # in powers of t
    one=geo(1); cas=geo(2)
    # tail SO(2)-Sp(1)[1]-SO(3)-Sp(1)[1] by transfer, exponents 2 Delta
    B=3*D
    def add(dic,k,e,ser):
        if k not in dic: dic[k]=Counter()
        for i,c_ in enumerate(ser):
            if c_: dic[k][e+i]+=c_
    st={0:None}; cur={}
    for q in range(-B,B+1): add(cur,q,0,one)
    def step(cur,V,pos,edge_):
        new={}
        for m in pos:
            acc=Counter()
            for q,ser in cur.items():
                e=edge_(q,m)
                for i,c_ in ser.items():
                    if e+i+V(m)<=2*K+40: acc[i+e]+=c_
            P=cas if m==0 else one; out=Counter()
            for i,c_ in acc.items():
                for j,p in enumerate(P):
                    if p: out[i+j+V(m)]+=c_*p
            new[m]=out
        return new
    ab=lambda x,y:abs(x+y)+abs(x-y); R=range(0,B+1)
    cur=step(cur,lambda m:abs(m)-4*abs(m),R,ab)                             # Sp(1)[1]
    cur=step(cur,lambda m:-2*abs(m),R,lambda q,m:ab(q,m)+abs(q))            # SO(3)
    cur=step(cur,lambda m:abs(m)-4*abs(m),R,lambda q,m:ab(q,m)+abs(m))      # Sp(1)[1]
    tot=Counter()
    for N in range(0,2*B+1):                                                # N = 2T
        s=N%2; leg=Counter()
        for a in range(-B,B+1):
            x=abs(N+2*a+s)+abs(N-2*a-s)                                     # 2(|T+a|+|T-a|), a in Z+s/2
            leg[x//2]+=1
        L1=Counter()
        for i,c_ in leg.items():
            for j,p in enumerate(one):
                if p: L1[i+j]+=c_*p
        two=Counter()
        for i,c_ in L1.items():
            for j,d_ in L1.items():
                if i+j-2*N<=4*K: two[i+j]+=c_*d_
        P=cas if N==0 else one
        W=Counter()
        for m,ser in cur.items():
            e=ab(N,m)
            for i,c_ in ser.items(): W[i+e]+=c_
        for i,c_ in W.items():
            for j,d_ in two.items():
                k=i+j-2*N
                if k<=2*K:
                    for l,p in enumerate(P):
                        if p and k+l<=2*K: tot[k+l]+=c_*d_*p
    assert all(k%2==0 and k>=0 for k,v in tot.items() if v); return [tot[2*i] for i in range(K+1)]
K=int(__import__("sys").argv[1]) if len(__import__("sys").argv)>1 else 5; h=run(K); r=list(hseries('so',(2,2,1,1,1,1,1,1),K)); print('two SO(2) legs      ',h); print('minimal orbit so(10)',r,'equal' if h==r else 'DIFFERENT')
