import sys,json
from orbit_elements import *
def powers(A,js):
    """A^(j-1) for j in js"""
    n=len(A); out=[]; Q=[[int(i==j) for j in range(n)] for i in range(n)]; k=0
    for j in js:
        while k<j-1: Q=mm(Q,A); k+=1
        out.append(Q)
    return out
class Ctx:
    def __init__(s,lam,seed=1): s.n=sum(lam)//2; s.N=2*s.n; s.x=element(lam,seed); s.D=dimC(lam)//2
    def emb(s,idx,M):
        G=[[0]*s.N for _ in range(s.N)]
        for a,i in enumerate(idx):
            for b,j in enumerate(idx): G[i][j]=M[a][b]
        return G
    def sub(s,idx): return [[s.x[i][j] for j in idx] for i in idx]
def F_sp(c,S):
    idx=[2*i+e for i in S for e in (0,1)]; A=c.sub(idx); return [('sp%d%s'%(len(S),tuple(S)),j,c.emb(idx,M)) for j,M in zip(range(2,2*len(S)+1,2),powers(A,range(2,2*len(S)+1,2)))]
def F_gl(c,S,name='u'):
    """gl on the Lagrangian span of e_i, i in S"""
    E=[2*i for i in S]; Fq=[2*i+1 for i in S]; A=c.sub(E); out=[]
    # projection of x to gl(L): A on e, -A^T on f ; for x in sp the f block is already -A^T
    for j,M in zip(range(1,len(S)+1),powers(A,range(1,len(S)+1))):
        G=[[0]*c.N for _ in range(c.N)]
        for a,i in enumerate(E):
            for b,k in enumerate(E): G[i][k]=M[a][b]; G[Fq[b]][Fq[a]]=(-M[a][b])%P
        out.append(('%s%d%s'%(name,len(S),tuple(S)),j,G))
    return out
def F_diag1(c,S):
    """diagonal sp(1) of the blocks S: Casimir"""
    A=[[sum(c.x[2*i+a][2*i+b] for i in S)%P for b in (0,1)] for a in (0,1)]; G=[[0]*c.N for _ in range(c.N)]
    for i in S:
        for a in (0,1):
            for b in (0,1): G[2*i+a][2*i+b]=A[a][b]
    return [('dsp1%s'%(tuple(S),),2,G)]
def F_tor(c,S):
    G=[[0]*c.N for _ in range(c.N)]
    for i in S: G[2*i][2*i]=1; G[2*i+1][2*i+1]=P-1
    return [('t%s'%(tuple(S),),1,G)]
def F_so(c,S):
    """so(k) acting on the index i of C^2 x C^k"""
    k=len(S); B=[[(c.x[2*i][2*j]+c.x[2*i+1][2*j+1])%P for j in S] for i in S]      # tr_2 ; antisymmetric part
    # x in sp: tr_2 x_ij = - tr_2 x_ji holds for J = J2 x 1 : check
    assert all((B[a][b]+B[b][a])%P==0 for a in range(k) for b in range(k))
    out=[]; degs=list(range(2,k,2)) if k%2 else list(range(2,k+1,2))
    for j,M in zip(degs,powers(B,degs)):
        G=[[0]*c.N for _ in range(c.N)]
        for a,i in enumerate(S):
            for b,l in enumerate(S): G[2*i][2*l]=M[a][b]; G[2*i+1][2*l+1]=M[a][b]
        out.append(('so%d%s'%(k,tuple(S)),j,G))
    return out
def F_tens(c,S,a,b):
    """sp(a) x so(b) on C^(2a) x C^b, S as an a x b grid: Casimirs of both factors, then the best chain of the small sp(a) (a <= 2) and the chain of so(b)"""
    g=[[S[i*b+k] for k in range(b)] for i in range(a)]; out=[]
    idx=[[2*g[i][k]+e for i in range(a) for e in (0,1)] for k in range(b)]
    def emb(M,T):
        G=[[0]*c.N for _ in range(c.N)]
        for k in range(b):
            for u,p in enumerate(T):
                for v,q in enumerate(T): G[idx[k][p]][idx[k][q]]=M[u][v]
        return G
    A=[[sum(c.x[idx[k][p]][idx[k][q]] for k in range(b))%P for q in range(2*a)] for p in range(2*a)]
    def block(T,js,nm):
        B=[[A[p][q] for q in T] for p in T]
        for j,M in zip(js,powers(B,js)): out.append((nm,j,emb(M,T)))
    block(range(2*a),range(2,2*a+1,2),'sp%dx%d'%(a,b))
    for i in range(a): block((2*i,2*i+1),[2],'sp1x%d'%b); 
    for i in range(a):
        M=[[1,0],[0,P-1]]; out.append(('t',1,emb(M,(2*i,2*i+1))))
    B=[[sum(c.x[idx[k][p]][idx[l][p]] for p in range(2*a))%P for l in range(b)] for k in range(b)]
    for m in range(b,1,-1):
        degs=list(range(2,m,2)) if m%2 else list(range(2,m+1,2)); C=[[B[k][l] for l in range(m)] for k in range(m)]
        for j,M in zip(degs,powers(C,degs)):
            G=[[0]*c.N for _ in range(c.N)]
            for k in range(m):
                for l in range(m):
                    for p in range(2*a): G[idx[k][p]][idx[l][p]]=M[k][l]
            out.append(('so%dx%d'%(m,a),j,G))
    return out
def gt_u(c,S): return sum([F_gl(c,S[:k]) for k in range(len(S),0,-1)],[])
def gt_so(c,S): return sum([F_so(c,S[:k]) for k in range(len(S),1,-1)],[])
def gt_1(c,S): return F_sp(c,S)+F_tor(c,S)
def gt_2(c,S): return F_sp(c,S)+F_sp(c,S[:1])+F_sp(c,S[1:])+F_diag1(c,S)+F_tor(c,S)
def strategies(S):
    """list of (name, function c -> list) ; S a tuple of block indices"""
    k=len(S)
    if k==1: return [('1',lambda c:gt_1(c,S))]
    if k==2: return [('2',lambda c:gt_2(c,S))]
    out=[('u%d'%k,lambda c:F_sp(c,S)+gt_u(c,S)),('so%d+1'%k,lambda c:F_sp(c,S)+gt_so(c,S)+F_diag1(c,S)+F_tor(c,S))]
    for a in range(2,k):
        if k%a==0: out.append(('sp%d*so%d'%(a,k//a),lambda c,a=a:F_sp(c,S)+F_tens(c,S,a,k//a)))
    for a in range(1,k//2+1):
        A,B=S[:a],S[a:]; sa,sb=strategies(A),strategies(B)
        for i,(na,fa) in enumerate(sa):
            for j,(nb,fb) in enumerate(sb):
                if 2*a==k and j<i: continue
                out.append(('(%s,%s)'%(na,nb),lambda c,fa=fa,fb=fb:F_sp(c,S)+fa(c)+fb(c)))
    return out
def count(c,fs):
    b={}; used=[]
    for nm,j,G in fs:
        if rank_add(b,bracket(G,c.x)): used.append((nm,j))
    return used
if __name__=='__main__':
    n=int(sys.argv[1]); L=sorted([p for p in parts(2*n) if isC(p) and p[0]>1],key=dimC); st=strategies(tuple(range(n)))
    if len(sys.argv)>2: L=[tuple(map(int,sys.argv[2].split('.')))]
    # check that the functions commute on a generic element
    c=Ctx(L[-1]); 
    def poisson(c,G,H):
        B=mm(G,H); C=mm(H,G); return sum((B[i][j]-C[i][j])*c.x[j][i] for i in range(c.N) for j in range(c.N))%P
    for nm,f in st:
        fs=f(c); assert all(poisson(c,g[2],h[2])==0 for g in fs for h in fs),nm
    print('sp(%d): %d chains, all functions commute'%(n,len(st)))
    for lam in L:
        c=Ctx(lam,int(__import__('os').environ.get('SEED','1'))); r=[]
        for nm,f in st: r.append((len(count(c,f(c))),nm))
        m=max(r)[0]; print(lam,'D =',c.D,'best',m,'missing',c.D-m,' chains',[nm for k,nm in r if k==m][:8],flush=True)
