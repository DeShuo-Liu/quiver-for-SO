"""python3 test_steps.py 16 8      through t^32, for c = 0,...,8
The identities behind the mixed quivers (section 4 of the note), as power series in x = t^2 for a fixed eigenvalue c.
T_p(c): the part of a quiver that belongs to a block so(p) with eigenvalues +c, -c, without the vector multiplet and the Casimir factor of the node with flux c itself.
S step:  T_(p+1)(c) = sum_{c'>=0} x^{(|c+c'|+|c-c'|)/2 - c'} P(c') T_p(c');     U step:  T_(p+2)(c) = sum over e, c' of x^{(|e+-c/2+-c'/2|)/2 - c'} P(c') T_p(c') / (1-x), 2e = c+c' mod 2."""
import sys
K=int(sys.argv[1]) if len(sys.argv)>1 else 24; C=int(sys.argv[2]) if len(sys.argv)>2 else 10
def geo(a,L):                                                                 # multiply by 1/(1-x^a)
    L=L[:]
    for i in range(a,len(L)): L[i]+=L[i-a]
    return L
def P(c,L): return geo(1,L) if c else geo(2,L)
def add(A,B,s,m=1):
    for i,b in enumerate(B):
        if i+s>=len(A): break
        if b: A[i+s]+=m*b
def T3(c): A=[0]*(K+1); [add(A,geo(1,[1]+[0]*K),max(abs(e),abs(c))) for e in range(-K-1,K+2) if max(abs(e),abs(c))<=K]; return A
def T4(c):                                                                    # two U(1) with fluxes u, v in Z + c/2;  f = 2u, exponent of x: (|u+c/2|+|u-c/2|)/2 = max(|f|,|c|)/2
    A=[0]*(K+1); one=[0]*(2*K+2)
    for f in range(-2*K-1,2*K+2):
        if (f-c)%2==0: one[max(abs(f),abs(c))]+=1
    for i,a in enumerate(one):
        for j,b in enumerate(one):
            if a and b and i+j<=2*K: A[(i+j)//2]+=a*b
    return geo(1,geo(1,A))
def S(T):
    def f(c):
        A=[0]*(K+1)
        for d in range(0,K+1):
            s=max(c,d)-d
            if s+0<=K: add(A,P(d,T(d)),s)
        return A
    return f
def U(T):
    def f(c):
        A=[0]*(K+1)
        for d in range(0,K+1):
            G=[0]*(2*K+8)
            for e2 in range(-2*K-4,2*K+5):
                if (e2-c-d)%2: continue
                s=sum(abs(e2+a*c+b*d) for a in (1,-1) for b in (1,-1)); assert s%4==0; s=s//4-d          # (1/2) sum |e+-c/2+-d/2| - d in x
                if 0<=s<=K: G[s]+=1
            Q=geo(1,P(d,T(d)))
            for s,g in enumerate(G[:K+1]):
                if g: add(A,Q,s,g)
        return A
    return f
def memo(f):
    D={}
    def g(c):
        if c not in D: D[c]=f(c)
        return D[c]
    return g
def vertex(c,a,b): return sum(abs(c+p*a+q*b) for p in (1,-1) for q in (1,-1))
def split(T,R):
    """block so(p+q) from so(p)+so(q) for p, q = 3 or 4 through an SO(4) node: fluxes (a+b)/2, (a-b)/2 with a+b+c even"""
    def f(c):
        A=[0]*(K+1)
        for a in range(0,K+1):
            for b in range(0,K+1):
                if (a+b+c)%2: continue
                s=vertex(c,a,b); assert s%4==0; s=s//4-a-b; X=P(a,T(a)); Y=P(b,R(b))
                for i,u in enumerate(X):
                    if u:
                        for j,v in enumerate(Y):
                            if v and 0<=i+j+s<=K: A[i+j+s]+=u*v
        return A
    return f
def E(c):
    """end SO(4)'=>Sp(1)-SO(2) at an Sp(1)' node with flux c/2: SO(4) fluxes n = N/2, N1=N2=c mod 2"""
    A=[0]*(K+1)
    for n1 in range(0,2*K+3):
        if (n1-c)%2: continue
        for n2 in range(-n1,n1+1):
            if (n2-c)%2: continue
            # SO(4): V=-2|n1+n2|-2|n1-n2| ; P: generic 1/(1-x)^2, n1=+-n2 != 0: 1/((1-x)(1-x^2)), 0: 1/(1-x^2)^2   (n in halves)
            base=abs(n1+c)+abs(n1-c)+abs(n2+c)+abs(n2-c)                       # 2*(sum |n_i +- c/2|)
            v=-2*(abs(n1+n2)+abs(n1-n2))
            pz=(1,1) if abs(n1)!=abs(n2) else ((1,2) if n1 else (2,2))
            for z in range(0,2*K+3):
                m=2*(abs(n1+z)+abs(n1-z)+abs(n2+z)+abs(n2-z))-8*z              # 2*(sum |2 n_i +- z| - 4|z|)
                s0=base+v+m
                # SO(2): sum over g of |g+z|+|g-z|
                if s0>4*K: continue
                for w in range(z,2*K+3):                                       # max(|g|,z)=w
                    mult=2*z+1 if w==z else 2
                    s=s0+4*w
                    if s>4*K: break
                    assert s%4==0 and s>=0
                    L=[0]*(K+1); L[s//4]=mult
                    for q in pz+((1,) if z else (2,))+(1,): L=geo(q,L)
                    add(A,L,0)
    return A
if __name__=='__main__':
    T={3:memo(T3)}; T[4]=memo(S(T[3])); T[5]=memo(S(T[4])); T[6]=memo(S(T[5])); T[7]=memo(S(T[6])); T[8]=memo(S(T[7]))
    R=range(0,C+1); ok=lambda f,g: all(f(c)==g(c) for c in R)
    print('order x^%d = t^%d, c = 0..%d'%(K,2*K,C))
    print('two U(1) = S step on SO(2)        :',ok(T4,T[4]))
    print('U step = two S steps, p = 3 -> 5   :',ok(memo(U(T[3])),T[5]))
    print('U step = two S steps, p = 4 -> 6   :',ok(memo(U(T[4])),T[6]))
    print('so(6) -> so(3)+so(3)              :',ok(memo(split(T[3],T[3])),T[6]))
    print('end SO(4)=>Sp(1)-SO(2)  = T_6      :',ok(memo(E),T[6]))
    # a leg Sp(1)-SO(2) on SO(4) is T[SO(4)] = T[SU(2)] x T[SU(2)], so two legs give T_4(a) T_4(b)
    print('end SO(4) with two legs = T_8      :',ok(memo(split(T[4],T[4])),T[8]))
