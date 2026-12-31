"""the same count for so(N): Casimirs of so(2) < so(3) < ... < so(N) (upper left blocks) on every nilpotent orbit"""
import sys,random
import orbit_elements as T
T.P=2147483629          # = 1 mod 4
from orbit_elements import *
P=T.P; assert P%4==1
def sqrt(a):
    a%=P
    if a==0 or pow(a,(P-1)//2,P)!=1: return None
    # Tonelli
    q=P-1; s=0
    while q%2==0: q//=2; s+=1
    z=2
    while pow(z,(P-1)//2,P)==1: z+=1
    m,c,t,r=s,pow(z,q,P),pow(a,q,P),pow(a,(q+1)//2,P)
    while t!=1:
        i,u=0,t
        while u!=1: u=u*u%P; i+=1
        b=pow(c,1<<(m-i-1),P); m,c=i,b*b%P; t=t*c%P; r=r*b%P
    return r
def isB(p): return all(p.count(a)%2==0 for a in set(p) if a%2==0)
def dimB(p):
    N=sum(p); return N*(N-1)//2-(sum(x*x for x in tr(p))-sum(1 for a in p if a%2))//2
def el(lam,rng):
    N=sum(lam); X=[[0]*N for _ in range(N)]; Q=[[0]*N for _ in range(N)]; pos=0; odd=[a for a in lam if a%2]; ev=sorted([a for a in lam if a%2==0],reverse=True)[::2]
    for a in odd:
        for i in range(a-1): X[pos+i+1][pos+i]=1
        for i in range(a): Q[pos+i][pos+a-1-i]=(-1)**i%P
        pos+=a
    for a in ev:
        for i in range(a-1): X[pos+i+1][pos+i]=1; X[pos+a+i+1][pos+a+i]=1
        for i in range(a): Q[pos+i][pos+a+a-1-i]=(-1)**i%P; Q[pos+a+a-1-i][pos+i]=(-1)**i%P
        pos+=2*a
    f=lambda u,v: sum(u[i]*sum(Q[i][j]*v[j] for j in range(N) if Q[i][j]) for i in range(N))%P
    B=[]
    while len(B)<N:
        v=[rng.randrange(P) for _ in range(N)]
        for b in B: c=f(b,v); v=[(x-c*y)%P for x,y in zip(v,b)]
        s=sqrt(f(v,v))
        if s: q=inv(s); B.append([x*q%P for x in v])
    M=[list(r) for r in zip(*B)]; A=mm(mm(minv(M),X),M); assert all((A[i][j]+A[j][i])%P==0 for i in range(N) for j in range(N)); return A
tot=ok=0
for N in range(3,int(sys.argv[1])+1):
    for lam in parts(N):
        if not isB(lam) or lam[0]==1: continue
        rng=random.Random(N); x=el(lam,rng); b={}; cnt=0
        for n in range(2,N+1):
            S=[r[:n] for r in x[:n]]; Q=S; j=2; k=n//2
            grads=[]
            # Casimirs tr S^(2j), gradient S^(2j-1); so(2): S itself.  For even n the Pfaffian is a root of the last one and gives no new direction at a generic point unless it vanishes there: use its gradient through the adjugate
            for i in range(1,k+1):
                grads.append(Q); Q=mm(mm(Q,S),S)
            for G in grads:
                E=[r+[0]*(N-n) for r in G]+[[0]*N for _ in range(N-n)]
                if rank_add(b,bracket(E,x)): cnt+=1
        tot+=1; ok+=cnt==dimB(lam)//2
        if cnt!=dimB(lam)//2: print(N,lam,dimB(lam)//2,cnt)
    print('so(%d):'%N,tot,'orbits so far,',ok,'complete',flush=True)
