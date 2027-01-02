"""sp(n): the nodes Sp(1) and Sp(2) at a singular point, T_1 and T_2, against ordinary nodes.          python3 check_T2.py
T_k(s;x) is the Hall-Littlewood formula of the note of 30 December (sp6_all_orbits_chains.pdf, section 2), evaluated at random points t, x of the field with 2^61-1 elements.
T_1 = U(1)_f with |f +- (s1-s2)/2|,   T_2 = SO(2)_w - Sp(1)_M with |M +- n_i|, n = (s1+s2+s3+s4)/2, (s1+s2-s3-s4)/2, (s1-s2+s3-s4)/2, (s1-s2-s3+s4)/2.  The sums over f, w, M are done exactly (no cutoff in t).
As in that note, the formula is taken at -s_2k for odd k."""
import itertools,random
P=(1<<61)-1; inv=lambda a: pow(a%P,P-2,P)
def pw(a,e): return pow(a,e,P) if e>=0 else inv(pow(a,-e,P))
def hl(k,s,r,y):
    """t=r^2, x=y^2"""
    n=2*k; t=r*r%P; x=y*y%P; a=[x*pw(t,2*k+1-2*i)%P for i in range(1,n+1)]; tot=0; q=t*t%P
    for p in itertools.permutations(range(n)):
        for e in itertools.product((1,-1),repeat=n):
            if e.count(-1)%2: continue
            b=[a[p[i]] if e[i]>0 else inv(a[p[i]]) for i in range(n)]; c=1
            for i in range(n): c=c*pw(b[i],s[i])%P
            num=den=1
            for i in range(n):
                for j in range(i+1,n):
                    for z in (b[i]*inv(b[j])%P,b[i]*b[j]%P): z=inv(z); num=num*(1-q*z)%P; den=den*(1-z)%P
            tot+=c*num%P*inv(den)
    K=1
    for i in range(1,k+1): K=K*inv((1-pw(t,4*i))*(1-x*x%P*pw(t,4*i-2))%P*(1-pw(t,4*i-2))%P*(1-inv(x*x)*pw(t,4*i-2)))%P
    return pw(t,2*sum((n-i-1)*s[i] for i in range(n)))*pow(1-q,n,P)%P*K%P*tot%P
geo=lambda a: inv(1-a)
def so2(M2,t,x):
    """sum over w = M mod 1 of t^(|w+M|+|w-M|) x^(2w) / (1-t^2),  M2 = 2M"""
    c=sum(pw(x,w) for w in range(-M2,M2+1,2))*pw(t,M2); g=lambda z: pw(t*t%P*z%P*z%P,1)*pw(t*z%P,M2)%P*geo(t*t%P*z%P*z%P); return (c+g(x)+g(inv(x)))%P*geo(t*t)%P
def T1(s,t,x): return so2(abs(s[0]-s[1]),t,x)                                       # |f+-d/2| with d=s1-s2 : the same sum with M=d/2
def T2(s,t,x):
    n=[s[0]+s[1]+s[2]+s[3],s[0]+s[1]-s[2]-s[3],s[0]-s[1]+s[2]-s[3],s[0]-s[1]-s[2]+s[3]]; n=[abs(v) for v in n]; top=max(n)+2; tot=0; q=t*t%P       # 2n_i
    f=lambda M2: pw(t,sum(max(M2,v) for v in n)-2*M2)*so2(M2,t,x)%P*(geo(q*q) if M2==0 else geo(q))
    for M2 in range(n[0]%2,top,2): tot+=f(M2)
    if (top-n[0])%2: top+=1
    # M2 >= top: f = t^(2 M2) so2(M2)/(1-t^2); so2 is a combination of (t x)^M2 and (t/x)^M2:  c1 (t x)^M2 + c2 (t/x)^M2
    a=x*x%P; d=inv(a-1); c1=(a*d+q*a%P*geo(q*a))%P; c2=(-d+q*inv(a)%P*geo(q*inv(a)))%P
    for c,z in ((c1,x),(c2,inv(x))): u=q*t%P*z%P; tot+=c*pw(u,top)%P*geo(u*u)%P*geo(q)%P*geo(q)
    return tot%P
if __name__=='__main__':
    R=random.Random(7); ok1=ok2=0; r,y=R.randrange(2,P),R.randrange(2,P); t,x=r*r%P,y*y%P; L1=[s for s in itertools.product(range(6),range(-5,6)) if s[0]>=abs(s[1])]
    print('T_1: %d fluxes, equal: %s'%(len(L1),all(hl(1,(a,-b),r,y)==T1((a,b),t,x) for a,b in L1)))
    L2=[s for s in itertools.product(range(5),range(5),range(5),range(-4,5)) if s[0]>=s[1]>=s[2]>=abs(s[3])]; L2=[s for s in L2 if s[0]<=4]
    print('T_2: %d fluxes, equal: %s'%(len(L2),all(hl(2,s,r,y)==T2(s,t,x) for s in L2)))
