"""The leg U(3) with 6 flavours as Sp(1)_p - SO(2) coupled to a piece R(l,p):   sum_a t^(sum|l_i-a_j|) V(a) q^(2 tr a - tr l)  =  sum_p R(l,p) V(p) T_p(q).
If R is the E6 theory (Argyres-Seiberg), then R(l,p) is invariant under the Weyl group of E6, which contains S6 x Z2 (obvious here) and the reflection in (1/2(1,1,1,-1,-1,-1),1/2) (not obvious).
R(0,0) has to be the series of C^2/E6."""
import itertools,random
from fractions import Fraction as Fr
T=36
def mul(a,b):
    c=[0]*(T+1)
    for i,x in enumerate(a):
        if x:
            for j in range(T+1-i): c[i+j]+=x*b[j]
    return c
def geo(d): return [int(i%d==0) for i in range(T+1)]
P={(3,):mul(mul(geo(2),geo(4)),geo(6)),(2,1):mul(mul(geo(2),geo(4)),geo(2)),(1,2):mul(mul(geo(2),geo(4)),geo(2)),(1,1,1):mul(mul(geo(2),geo(2)),geo(2))}
def legs(l,K=3):
    """{w: series} for w = 2 tr a - tr l"""
    c=sum(l)/6; W=int(T/2+max(abs(x-c) for x in l))+4; lo=l[0]-int(l[0]-c)-W; A=[l[0]+i for i in range(-W-8,W+9)]; f={}
    E={a:sum(abs(x-a) for x in l) for a in A}
    for a in A:
        for b in A:
            if b>a: continue
            for d in A:
                if d>b: continue
                e=E[a]+E[b]+E[d]-4*(a-d)
                if e>T+abs(2*(a+b+d)-sum(l)) or e>2*T: continue
                w=2*(a+b+d)-sum(l)
                if w<0: continue
                p=(3,) if a==d else (1,1,1) if a>b>d else (2,1); g=f.setdefault(w,{}); g.setdefault(p,{}); g[p][e]=g[p].get(e,0)+1
    return f
def R(l,n):
    """R(l,p), n=2p, as a list of coefficients; the exponents are integers"""
    f=legs(l); out=None
    def s(w):
        """t^(-w) f_w"""
        r=[0]*(T+1)
        for p,m in f.get(w,{}).items():
            for e,c in m.items():
                k=e-w; assert k==int(k); k=int(k)
                for i in range(max(0,-k),T+1-max(k,0)):
                    if 0<=i+k<=T: r[i+k]+=c*P[p][i]
                assert k>=0 or all(P[p][i]==0 for i in range(0)),(k,)
        return r
    def G(w): a=s(w); b=s(w+2); return [x-(b[i-2] if i>=2 else 0) for i,x in enumerate(a)]
    g=G(n)
    if n>=2: g=[x-y for x,y in zip(g,G(n-2))]
    d=4 if n==0 else 2; g=[x-(g[i-d] if i>=d else 0) for i,x in enumerate(g)]; return [0]*(2*n)+g[:T+1-2*n]
H=Fr(1,2); be=([H,H,H,-H,-H,-H],H)
def refl(l,p):
    k=sum(x*y for x,y in zip(l,be[0]))+p; return [x-k*y for x,y in zip(l,be[0])],p-k*be[1]
if __name__=='__main__':
    show=lambda r: ' + '.join('%d t^%d'%(c,i) for i,c in enumerate(r) if c)[:110]; rnd=random.Random(3); ok=0; n=0
    L=[([0]*6,1),([1,0,0,0,0,-1],0),([H,H,H,-H,-H,-H],H),([1,1,0,0,0,0],0),([1,0,0,0,0,0],H),([1,1,1,1,1,0],H),([1,1,0,0,-1,-1],0),([1,0,0,0,0,-1],1),([2,0,0,0,-1,-1],0),([1,1,1,0,0,0],H)]
    for l,p in L:
        t=sum(Fr(x) for x in l)/6; l0=[Fr(x)-t for x in l]; l1,p1=refl(l0,Fr(p)); a=R([Fr(x) for x in l],int(2*p)); l1=sorted(l1,reverse=True); b=R(l1,int(2*abs(p1))); n+=1; ok+=a==b
        print('l=%s p=%s  ~  l=%s p=%s : %s   %s'%([str(x) for x in l],p,[str(x) for x in l1],abs(p1),a==b,show(a)))
    print(ok,'of',n,'equal, through t^%d'%T)
