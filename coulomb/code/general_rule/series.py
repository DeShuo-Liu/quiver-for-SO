"""Hilbert series: of the so(N) chains (so_series.cpp), of the orbits without a quiver (orbit_series.cpp).  x = t^2, all numbers modulo p = 2^61-1."""
import subprocess,os
import quiver as Q
P=(1<<61)-1; HERE=os.path.dirname(os.path.abspath(__file__)); inv=lambda y:pow(y,P-2,P)
def binary(name):
    b=os.path.join(os.environ.get('BUILD',HERE),name); s=os.path.join(HERE,name+'.cpp')
    if not os.path.exists(b) or os.path.getmtime(b)<os.path.getmtime(s): t='%s.%d'%(b,os.getpid()); subprocess.run(['g++','-O3','-march=native','-fopenmp','-std=c++17','-o',t,s],check=True); os.replace(t,b)
    return b
def job(l,K,label):
    """label[j]: 1 = the common reflection of the j-th group is not gauged, 2,3,.. = gauged, equal labels = only the product is gauged"""
    N=sum(l); node,G=Q.so_chain(tuple(l)); st={i:(label[k] if label else k+2) for k,g in enumerate(G) for i in g}; o=[]
    for n in range(2,N):
        t,r,f=node.get(N-n,('Sp',0,0)); o.append('%d 0'%r if t=='Sp' else '%d %d'%(r//2,st.get(N-n,1)))
    return '%d %d %s'%(K,N,' '.join(o))
def chain_series(jobs):
    """jobs = [(l, K, label or None), ...] -> coefficients of x^0..x^K"""
    r=subprocess.run([binary('so_series')],input='\n'.join(job(*j) for j in jobs)+'\n',capture_output=True,text=True,check=True).stdout.splitlines(); assert not any('ODD' in s for s in r); return [[int(x) for x in s.split()] for s in r]
def solve(A,b):
    n=len(A); M=[r[:]+[c] for r,c in zip(A,b)]
    for i in range(n):
        p=next(j for j in range(i,n) if M[j][i]); M[i],M[p]=M[p],M[i]; z=inv(M[i][i]); M[i]=[y*z%P for y in M[i]]
        for j in range(n):
            if j!=i and M[j][i]: z=M[j][i]; M[j]=[(y-z*w)%P for y,w in zip(M[j],M[i])]
    return [r[-1] for r in M]
def numerator(program,alg,N,line,D):
    """palindromic numerator of degree D over (1-x)^(2D), from values at points; two more points are used as a check"""
    m=D//2+1; np=m+2; x0=1234567; x=[x0+i for i in range(np)]
    o=subprocess.run([binary(program),alg,str(N),str(np),str(x0)],input=' '.join(map(str,line))+'\n',capture_output=True,text=True,check=True).stdout; v=[int(y) for y in o.split('|')[1].split()]
    row=lambda y:[(pow(y,k,P)+(pow(y,D-k,P) if D-k!=k else 0))%P for k in range(m)]; rhs=[a*pow(1-y,2*D,P)%P for a,y in zip(v,x)]; c=solve([row(y) for y in x[:m]],rhs[:m])
    assert all(sum(a*b for a,b in zip(row(y),c))%P==z for y,z in zip(x[m:],rhs[m:])),line; return [c[min(k,D-k)] for k in range(D+1)]
def expand(D,n,K):
    s=[(n[i] if i<len(n) else 0)%P for i in range(K+1)]
    for _ in range(2*D):
        for i in range(1,K+1): s[i]=(s[i]+s[i-1])%P
    return s
