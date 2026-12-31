"""What the Sp(k) nodes with 4k half-hypermultiplets are.  Everything is computed at random fugacities modulo 2^61-1, or with exact characters.
1. T_1 = U(1) with two flavours, for all fluxes s_1 <= 4, through t^12.
2. T_2 = SO(2) - Sp(1) with one half-hypermultiplet in (2, 8_s) of Sp(1) x SO(8), for all fluxes s_1 <= 3, through t^12.
3. T_3 at zero flux = SO(2) - Sp(1) - (a theory of rank one), and the Hilbert series of the rank one theory is that of the E_7 singularity C^2/Gamma, through t^80.
   For k = 4, 5, 6 the same step leaves a theory of rank k-2 whose lowest function has degree 8, while every U, SU, SO or Sp node has a Casimir invariant of degree 2 or 4.
4. T_n is the kernel of the branching of Hall-Littlewood functions from sp(n) to sp(n-1):
      W_n(x_1..x_n; l) = sum_m t^V(m) P(t;m) T_n(t; x_n; l, m, 0) W_(n-1)(x_1..x_(n-1); m) ,   W_n(x; l) = t^delta(l) (1-t^2)^n PE[t^2 chi_adj] Psi^l(x)   (wall T[SO(2n+1)] with flux l).
   For l = 0 this is the chain of the regular orbit.  Tested for n = 2, 3, 4."""
import itertools,random
from collections import defaultdict
from check_chains import *
P=P61; inv=lambda a: pow(a,P-2,P); compile_()
def ser(deg,K):
    s=[1]+[0]*K
    for d in deg:
        for i in range(2*d,K+1): s[i]=(s[i]+s[i-2*d])%P
    return s
def table(k,F,x,K): T=Node([x],K); [T.want(0,k,f) for f in F]; T.flush(); return T.c
def test1(K=12):
    x=random.Random(3).randrange(2,P-1); ix=inv(x); px=lambda e: pow(x,e,P) if e>=0 else pow(ix,-e,P); F=[(a,b) for a in range(5) for b in range(-a,a+1)]; H=table(1,F,x,K); ok=0
    for a,b in F:
        tot=[0]*(K+1); c=a-b
        for m2 in range(-2*K-2*c-2,2*K+2*c+3):                                       # m = m2/2 in Z + c/2 ; |m+c/2| + |m-c/2|
            if (m2-c)%2: continue
            e=(abs(m2+c)+abs(m2-c))//2-c
            if e<=K:
                for i,y in enumerate(ser([1],K-e)): tot[e+i]=(tot[e+i]+px(m2)*y)%P
        ok+=tot==H[0,1,(a,b)]
    print('T_1 = U(1) with two flavours: %d of %d fluxes agree through t^%d'%(ok,len(F),K))
def test2(K=12):
    x=random.Random(4).randrange(2,P-1); ix=inv(x); px=lambda e: pow(x,e,P) if e>=0 else pow(ix,-e,P); F=[]; ok=0
    for s in itertools.product(range(4),repeat=4):
        if list(s)==sorted(s,reverse=True): F+=[s]+([s[:3]+(-s[3],)] if s[3] else [])
    H=table(2,F,x,K)
    for s in F:
        w=[sum(a*b for a,b in zip(g,s)) for g in itertools.product((1,-1),repeat=4) if g.count(-1)%2==0]; par=sum(s)%2; tot=[0]*(K+1)   # w = twice the weights of 8_s ; both fluxes in Z + par/2
        for a in range(par,2*K+2*sum(map(abs,s))+4,2):                                # m = a/2 >= 0 on Sp(1), n = b/2 on SO(2)
            b0=sum(abs(a+y) for y in w)//2-2*a
            for b in range(-(4*K+4*sum(map(abs,s))+8)+par,4*K+4*sum(map(abs,s))+9,2):
                e=(abs(b+a)+abs(b-a))//2+b0-e0(2,s)
                if 0<=e<=K:
                    for i,y in enumerate(ser([1,2] if a==0 else [1,1],K-e)): tot[e+i]=(tot[e+i]+px(b)*y)%P
        ok+=tot==H[0,2,s]
    print('T_2 = SO(2) - Sp(1) with a half-hyper (2,8_s): %d of %d fluxes agree through t^%d'%(ok,len(F),K))
def test3(K=80):
    def mul(A,B,K):
        r=defaultdict(int)
        for (a,b),u in A.items():
            for (c,d),v in B.items():
                if a+c<=K: r[a+c,b+d]+=u*v
        return {k:v for k,v in r.items() if v}
    def rest(k,K):
        H={(0,0):1}                                                                  # T_k(x;0) = prod_(j=k..2k-1) (1-t^(4j)) / prod_(i=1..k) prod_e (1 - x^(2e) t^(4i-2)), e = 1, 0, -1 ; compared with node.cpp first
        for j in range(k,2*k): H=mul(H,{(0,0):1,(4*j,0):-1},K)
        for i in range(1,k+1):
            for e in (1,0,-1): H=mul(H,{((4*i-2)*a,e*a):1 for a in range(K//(4*i-2)+1)},K)
        k0=min(K,30); x=random.Random(5).randrange(2,P-1); T=table(k,[(0,)*(2*k)],x,k0)[0,k,(0,)*(2*k)]; num=[0]*(k0+1)
        for (a,b),v in H.items():
            if a<=k0: num[a]=(num[a]+v*(pow(x,2*b,P) if b>=0 else pow(inv(x),-2*b,P)))%P
        assert num==T
        # H = sum_m [sum_n t^(|n+m|+|n-m|) x^(2n)/(1-t^2)] E_m(t), so the coefficients C_n of x^(2n) give C_0 - C_1 = E_0 = P_Sp(1)(0) R_0 = R_0/(1-t^4)
        R=[H.get((a,0),0)-H.get((a,1),0) for a in range(K+1)]
        for i in range(K,3,-1): R[i]-=R[i-4]
        return R
    show=lambda R: ' '.join('+%d t^%d'%(a,i) for i,a in enumerate(R[:31]) if a)+' ...'
    R=rest(3,K); e7=[0]*(K+1); e7[0]=e7[18]=1
    for d in (8,12):
        for i in range(d,K+1): e7[i]+=e7[i-d]
    print('T_3 = SO(2) - Sp(1) - (rank one theory) at zero flux; the rank one theory has the series of the E_7 singularity, (1+t^18)/((1-t^8)(1-t^12)), through t^%d: %s'%(K,R==e7)); print('   ',show(R))
    for k in (4,5,6): R=rest(k,30); print('T_%d without SO(2) - Sp(1):  %s'%(k,show(R)),flush=True)
def W(n,l,xs,K):
    """W_n / t^delta(l)"""
    ix=[inv(a) for a in xs]; tot=[0]*(K+1)
    for p in itertools.permutations(range(n)):
        for g in itertools.product((0,1),repeat=n):
            y=[ix[p[i]] if g[i] else xs[p[i]] for i in range(n)]; yi=[xs[p[i]] if g[i] else ix[p[i]] for i in range(n)]; c=1; z=[]
            for i in range(n): c=c*pow(y[i],l[i],P)%P
            for i in range(n): z+=[yi[i]*yi[i]%P]+[yi[i]*a%P for j in range(i+1,n) for a in (y[j],yi[j])]
            for a in z: c=c*inv((1-a)%P)%P
            s=[c]+[0]*K
            for a in z:
                for i in range(K,1,-1): s[i]=(s[i]-a*s[i-2])%P
            tot=[(a+b)%P for a,b in zip(tot,s)]
    r=[]
    for i in range(n): r+=[xs[i]*xs[i]%P,ix[i]*ix[i]%P]+[a*b%P for j in range(i) for a in (xs[i],ix[i]) for b in (xs[j],ix[j])]
    for a in r:
        for i in range(2,K+1): tot[i]=(tot[i]+a*tot[i-2])%P
    return tot
def test4():
    delta=lambda n,l: sum((2*(n-i)-1)*l[i] for i in range(n))
    for n,K,M in ((2,12,3),(3,10,2),(4,8,1)):
        rng=random.Random(n); xs=[rng.randrange(2,P-1) for _ in range(n)]; ok=tot=0; T=Node([xs[-1]],K); w={}
        for l in itertools.combinations_with_replacement(range(M,-1,-1),n):
            out=[0]*(K+1); L=[]; tot+=1
            for m in itertools.combinations_with_replacement(range(max(l)+K+1,-1,-1),n-1):
                f=flux(n,(l,0),(m,0)); e=e0(n,f)+V(2*n-1,m)+delta(n-1,m)-delta(n,l); assert e>=0
                if e<=K: L.append((m,f,e)); T.want(0,n,f)
            T.flush()
            for m,f,e in L:
                if m not in w: w[m]=W(n-1,m,xs[:-1],K)
                s=[1]+[0]*K
                for g in (w[m],T.c[0,n,f],dress(2*n-1,m,K)): s=[sum(s[a]*g[i-a] for a in range(i+1))%P for i in range(K+1)]
                for i in range(K+1-e): out[i+e]=(out[i+e]+s[i])%P
            ok+=out==W(n,l,xs,K)
        print('branching of Hall-Littlewood functions from sp(%d) to sp(%d) with kernel T_%d: %d of %d weights l with l_1 <= %d agree through t^%d above the leading term'%(n,n-1,n,ok,tot,M,K),flush=True)
if __name__=='__main__': test1(); test2(); test3(); test4()
