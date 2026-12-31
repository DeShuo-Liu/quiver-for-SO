"""Hilbert series of all nilpotent orbit closures of sp(n) (of the normalisation if the closure is not normal), and of the parts of their covers on which the component group acts by a character:
H = t^deg N(x)/(1-x)^(2D), x = t^2, N palindromic.  From the localisation formula on G x^P g_{>=2} (orbit_series.cpp) at some points x of the field with 2^61-1 elements, and interpolation; further points
check the result.  No quiver is used.  usage: python3 orbit_series.py n   for n = 6 it compares the closures with numerators.json and the covers with covers.json, for n = 3, 4, 5 the closures with
../sp3_to_sp5_all_orbits/numerators.json"""
import sys,os,json,subprocess,itertools
P=(1<<61)-1; inv=lambda y:pow(y,P-2,P)
HERE=os.path.dirname(os.path.abspath(__file__)); OLD=os.path.join(HERE,'..','sp3_to_sp5_all_orbits'); sys.path.insert(0,OLD)
from dual_partitions import parts,isC,dimC
def hwt(lam):
    w=sorted((x for a in lam for x in range(a-1,-a,-2)),reverse=True); return w[:len(w)//2]
def chars(lam):
    """(J, weight mu, power of t of the first function) of every non-trivial character of the component group"""
    h=hwt(lam); n=len(h); ev=sorted({a for a in lam if a%2==0}); out=[]
    dims={j:sum(1 for a in lam if a%2==0 and a>=2*j+2) for j in range(max(lam)//2+1)}; js=[a//2-1 for a in ev]; rep=[min(j for j in dims if dims[j]==dims[k]) for k in js]
    for r in range(1,len(rep)+1):
        for J in itertools.combinations(sorted(rep),r):
            deg=sum(dims[j]*(2*j+1) for j in J); mu=[0]*n
            for j in J:
                k=[i for i in range(n) if h[i]==2*j+1]; assert len(k)==dims[j]
                for i in k: mu[i]+=1
            out.append((J,tuple(mu),deg))
    return out
def solve(vals,xs,D,deg):
    """N(t)=t^deg M(x), M palindromic of degree D-deg; vals = H/t^deg"""
    m=D-deg; k=m//2+1; assert len(xs)>=k+1; A=[]
    for v,x in zip(vals,xs): A.append([(pow(x,i,P)+(pow(x,m-i,P) if 2*i!=m else 0))%P for i in range(k)]+[v*pow(1-x,2*D,P)%P])
    B=[r[:] for r in A[:k]]
    for c in range(k):
        p=next(r for r in range(c,k) if B[r][c]); B[c],B[p]=B[p],B[c]; q=inv(B[c][c]); B[c]=[y*q%P for y in B[c]]
        for r in range(k):
            if r!=c and B[r][c]: f=B[r][c]; B[r]=[(y-f*z)%P for y,z in zip(B[r],B[c])]
    s=[B[i][k] for i in range(k)]; s=[y if y<P//2 else y-P for y in s]
    for r in A[k:]: assert sum(a*b for a,b in zip(r,s))%P==r[k],'check point'
    assert all(abs(y)<1<<50 for y in s),s
    return [s[min(i,m-i)] for i in range(m+1)]
def covers(A,K=12):
    """closures and covers from the isotypic parts A = {name: [D, deg, N]}: a cover is a set of characters that is closed under products.  Values at the two points of evaluate.py, and the series
    in t through t^K"""
    from evaluate import V1,V2,MM; from math import comb
    def ser(D,d,N): return [0 if k<d or (k-d)%2 else sum(N[j]*comb(2*D-1+(k-d)//2-j,(k-d)//2-j) for j in range(min((k-d)//2,len(N)-1)+1)) for k in range(K+1)]
    def val(D,d,N): return [pow(pow(v,MM//2,P),d,P)*sum(y*pow(pow(v,MM,P),i,P) for i,y in enumerate(N))%P*inv(pow(1-pow(v,MM,P),2*D,P))%P for v in (V1,V2)]
    O={}; out={}
    for k in A: O.setdefault(k.split('~')[0],[]).append(k)
    for o,ks in O.items():
        ch={frozenset(k.split('~')[1].replace('c','')) if '~' in k else frozenset():k for k in ks}; subs={frozenset([frozenset()])}
        while True:
            new={frozenset(set(S)|{a^b for a in S for b in S|{x}}|{x}|{x^b for b in S}) for S in subs for x in ch}
            if new<=subs: break
            subs|=new
        for S in sorted(subs,key=lambda s:(len(s),sorted(map(sorted,s)))):
            nm=o+('~'+'+'.join(sorted(ch[x].split('~')[1] for x in S if x)) if len(S)>1 else '')
            out[nm]=dict(D=A[o][0],points=[sum(z)%P for z in zip(*[val(*A[ch[x]]) for x in S])],tseries=[sum(z) for z in zip(*[ser(*A[ch[x]]) for x in S])])
    return out
if __name__=='__main__':
    n=int(sys.argv[1]); L=sorted([p for p in parts(2*n) if isC(p) and p[0]>1],key=dimC); jobs=[]; J={}
    for lam in L:
        D=dimC(lam)//2; nm='sp%d_%s'%(n,'.'.join(map(str,lam))); h=hwt(lam)
        for key,mu,deg in [('',(0,)*n,0)]+[('~'+('c' if d%2 else '')+''.join(map(str,j)),mu,d) for j,mu,d in chars(lam)]:
            if D<deg: J[nm+key]=(D,deg,None); continue
            k=(D-deg)//2+3; xs=list(range(2,2+k)); jobs.append('%s %d %s %s %d %s'%(nm+key,n,' '.join(map(str,h)),' '.join(map(str,mu)),k,' '.join(map(str,xs)))); J[nm+key]=(D,deg,xs)
    X=os.path.join(HERE,'orbit_series')
    if not os.path.exists(X): subprocess.run(['g++','-O3','-march=native','-fopenmp','-o',X,X+'.cpp'],check=True)
    p=subprocess.Popen([X],stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True); import threading
    threading.Thread(target=lambda:(p.stdin.write('\n'.join(jobs)+'\n'),p.stdin.close())).start(); out={}
    for l in p.stdout:
        a=l.split(); D,deg,xs=J[a[0]]; N=solve([int(y) for y in a[1:]],xs,D,deg); out[a[0]]=[D,deg,N]; print('%-28s D = %d, degree %d,'%(a[0],D,deg),N[:4],flush=True)
    S=json.load(open((HERE if n==6 else OLD)+'/numerators.json')); bad=0
    for k,(D,deg,N) in out.items():
        if '~' not in k: a,b=S[k]; bad+=a!=D or [int(x) for x in b]+[0]*(len(N)-len(b))!=N
    print(sum('~' not in k for k in out),'closures of sp(%d),'%n,bad,'different from the list')
    if n==6: C=json.load(open(HERE+'/covers.json')); N=covers(out); print(len(N),'closures and covers,',sum(C.get(k)!=v for k,v in N.items())+len(set(C)-set(N)),'different from covers.json')
