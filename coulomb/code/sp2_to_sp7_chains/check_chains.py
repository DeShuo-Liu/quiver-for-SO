"""Evaluates the chain of an orbit (rule.py) and compares it with the orbit closure, with all sp(n) charges: both sides are series in t whose coefficients are taken at random fugacities x_1..x_n modulo 2^61-1.

H(t;x) = sum over the fluxes m_j of the SO(N_j) nodes of   prod_j t^(V(m_j) + f_j |m_j|) P(t;m_j)   prod_j T_(k_j)(t; x_j; m_(j-1), m_j, 0,...,0) ,        |m| = sum_i |m_i| ,
V = -2 sum_(positive roots) |alpha(m)| and P as usual, integer fluxes, T_k from node.cpp.
gauged reflection of a group:  half the sum of H and of the same sum restricted to fluxes with last entry 0 in all nodes of the group, where the invariant of degree r' of the unbroken SO(2r') (the Pfaffian)
                               counts with 1/(1+t^(2r')) instead of 1/(1-t^(2r'))
fixed reflection of a group:   the node SO(2r) is replaced by Sp(r-1) with fluxes m_1..m_(r-1), its V and its P, and by a number eps = 0 or 1;  an Sp node whose neighbours have eps and eps' gets one more flux 1
                               in T_k if eps+eps' is odd
usage: python3 check_chains.py n K [seed [orbit ...]]    for example   python3 check_chains.py 6 8 1 12 4.3.3.2"""
import sys,os,random,subprocess,itertools,time
from collections import Counter
from rule import *
P61=(1<<61)-1; HERE=os.path.dirname(os.path.abspath(__file__))
def compile_():
    for f in ('node','orbit'):
        b=os.path.join(HERE,f)
        if not os.path.exists(b) or os.path.getmtime(b)<os.path.getmtime(b+'.cpp'): subprocess.run(['g++','-O3','-march=native','-fopenmp','-o',b,b+'.cpp'],check=True)
def V(N,m): return -2*sum(abs(a+b)+abs(a-b) for i,a in enumerate(m) for b in m[:i])-(2*sum(map(abs,m)) if N%2 else 0)
def dress(N,m,K,twisted=False):
    """P(t;m) for SO(N)"""
    deg=[]
    for v,k in sorted(Counter(map(abs,m)).items(),reverse=True):
        deg+=list(range(1,k+1)) if v else [2*d for d in range(1,k+1)] if N%2 else [2*d for d in range(1,k)]+[k]
    s=[1]+[0]*K; pf=deg.pop() if twisted else None
    for d in deg:
        for i in range(2*d,K+1): s[i]+=s[i-2*d]
    if twisted:
        for i in range(2*pf,K+1): s[i]-=s[i-2*pf]
    return s
def e0(k,s): return sum((2*k-1-2*((i+1)//2))*s[i] for i in range(2*k))
class Node:
    """values of T_k, computed in groups by node.cpp"""
    def __init__(s,xs,K): s.xs=xs; s.K=K; s.c={}; s.todo=set()
    def want(s,*a):
        if a not in s.c: s.todo.add(a)
    def flush(s):
        L=sorted(s.todo); s.todo=set()
        if not L: return
        r=subprocess.run([os.path.join(HERE,'node')]+list(map(str,s.xs)),input='\n'.join('%d %d %d %s'%(j,k,s.K,' '.join(map(str,f))) for j,k,f in L)+'\n',capture_output=True,text=True,check=True).stdout.split('\n')
        for a,l in zip(L,r): v=list(map(int,l.split())); assert v[0]==e0(a[1],a[2]); s.c[a]=v[1:]
def flux(k,left,right):
    """fluxes of the two neighbours -> dominant flux of SO(4k).  A state is (fluxes, eps)"""
    a=list(left[0]+right[0])+[1]*((left[1]+right[1])%2); assert len(a)<=2*k; neg=sum(x<0 for x in a)%2; a=sorted(map(abs,a),reverse=True)+[0]*(2*k-len(a))
    if neg: a[-1]=-a[-1]
    return tuple(a)
def states(N,M,how):
    r=N//2
    if how=='fixed': return [(m,e) for m in itertools.combinations_with_replacement(range(M,-1,-1),r-1) for e in (0,1)]
    o=[(m,0) for m in itertools.combinations_with_replacement(range(M,-1,-1),r)]
    if how=='twisted': return [s for s in o if s[0][-1]==0]
    return o+[(m[:-1]+(-m[-1],),0) for m,_ in o if N%2==0 and m[-1]]
def evaluate(nodes,how,K,T):
    """how[j] for the SO node j = 1..n-1: 'plain', 'twisted' or 'fixed'"""
    n=(len(nodes)+1)//2; M=K//2+1; ks=[nodes[2*j][1] for j in range(n)]; so=[None]+[nodes[2*j-1][1:] for j in range(1,n)]
    lev=[[((),0)]]+[states(so[j][0],M,how[j]) for j in range(1,n)]+[[((),0)]]
    full=lambda j,s: s[0]+(0,) if how.get(j)=='fixed' else s[0]
    w=lambda j,s: V(so[j][0],full(j,s))+so[j][1]*sum(map(abs,s[0])) if 0<j<n else 0
    W=[{s:w(j,s) for s in lev[j]} for j in range(n+1)]; X=[{(a,b):flux(ks[j],a,b) for a in lev[j] for b in lev[j+1]} for j in range(n)]; EX=[{q:e0(ks[j],f) for q,f in X[j].items()} for j in range(n)]
    L=[{lev[0][0]:0}]; R=[None]*n+[{lev[n][0]:0}]                                                                      # lowest exponents of what is to the left and to the right
    for j in range(n): L.append({b:min(L[j][a]+EX[j][a,b] for a in lev[j])+W[j+1][b] for b in lev[j+1]})
    for j in range(n-1,-1,-1): R[j]={a:min(EX[j][a,b]+W[j+1][b]+R[j+1][b] for b in lev[j+1]) for a in lev[j]}
    low=min((L[j][s]+R[j][s] for j in range(1,n) for s in lev[j] if any(s[0]) or s[1]),default=1); assert low>0,'the sum diverges'
    good=[[s for s in lev[j] if L[j][s]+R[j][s]<=K] for j in range(n+1)]; assert all(abs(x)<M for g in good for s in g for x in s[0])
    use=[[(a,b) for a in good[j] for b in good[j+1] if L[j][a]+EX[j][a,b]+W[j+1][b]+R[j+1][b]<=K] for j in range(n)]
    for j in range(n):
        for q in use[j]: T.want(j,ks[j],X[j][q])
    T.flush(); st={lev[0][0]:(0,[1]+[0]*K)}
    for j in range(n):
        new={}
        for a,b in use[j]:
            if a not in st: continue
            o,s=st[a]; h=T.c[j,ks[j],X[j][a,b]]; e=o+EX[j][a,b]+W[j+1][b]; top=K-R[j+1][b]; acc=new.setdefault(b,{})
            for u,cu in enumerate(s):
                if cu:
                    for y in range(min(K,top-e-u)+1):
                        if h[y]: acc[e+u+y]=(acc.get(e+u+y,0)+cu*h[y])%P61
        st={}
        for b,acc in new.items():
            if not acc: continue
            lo=min(acc); s=[acc.get(lo+i,0) for i in range(K+1)]
            if j+1<n:
                d=dress(so[j+1][0],b[0],K,how[j+1]=='twisted') if how[j+1]!='fixed' else dress(so[j+1][0]-1,b[0],K); s=[sum(s[u]*d[i-u] for u in range(i+1))%P61 for i in range(K+1)]
            st[b]=(lo,s)
    lo,s=st[lev[n][0]]; return [s[i-lo] if 0<=i-lo<=K else 0 for i in range(K+1)]
def series(l,K,T,nodes=None,refl=None):
    if nodes is None: nodes,refl=chain(l)
    n=sum(l)//2; G=[g for g,t in refl if t=='gauged']; tot=[0]*(K+1); base={j:'plain' for j in range(1,n)}; base.update({j:'fixed' for g,t in refl if t=='fixed' for j in g})
    for c in range(len(G)+1):
        for sub in itertools.combinations(G,c):
            how=dict(base); how.update({j:'twisted' for g in sub for j in g}); tot=[(a+b)%P61 for a,b in zip(tot,evaluate(nodes,how,K,T))]
    q=pow(2**len(G),P61-2,P61); return [a*q%P61 for a in tot]
def orbit_series(l,xs,K): return list(map(int,subprocess.run([os.path.join(HERE,'orbit'),str(len(xs)),str(K)]+list(map(str,xs))+list(map(str,l)),capture_output=True,text=True,check=True).stdout.split()))
if __name__=='__main__':
    compile_(); n=int(sys.argv[1]); K=int(sys.argv[2]); seed=int(sys.argv[3]) if len(sys.argv)>3 else 1; rng=random.Random(seed); xs=[rng.randrange(2,P61-1) for _ in range(n)]; T=Node(xs,K)
    only=[tuple(map(int,a.split('.'))) for a in sys.argv[4:]]; ok=tot=0; print('sp(%d), series through t^%d at random fugacities (seed %d)'%(n,K,seed),flush=True)
    for l in orbits(n):
        if only and l not in only: continue
        t0=time.time(); a=series(l,K,T); b=orbit_series(l,xs,K); tot+=1; ok+=a==b; print('%-28s D = %-3d %s   %.0fs'%(l,half_dim(l),'equal' if a==b else 'DIFFERENT first at t^%d'%next(i for i in range(K+1) if a[i]!=b[i]),time.time()-t0),flush=True)
    print('%d of %d orbits agree through t^%d'%(ok,tot,K))
