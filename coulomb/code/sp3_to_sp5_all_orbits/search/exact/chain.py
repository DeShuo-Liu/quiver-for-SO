"""T_rho[SO(2n+1)] chains whose most singular point is the orbit closure lam of sp(n): dual partition, node dimensions, flavours"""
from fractions import Fraction as F
import sys
def tr(p): return [sum(1 for x in p if x>i) for i in range(p[0])] if p else []
def parts(n,m=None):
    m=m or n
    if n==0: yield (); return
    for a in range(min(n,m),0,-1):
        for r in parts(n-a,a): yield (a,)+r
def okC(p): return all(p.count(a)%2==0 for a in set(p) if a%2)
def okB(p): return all(p.count(a)%2==0 for a in set(p) if a%2==0)
def collB(p):
    p=list(p)
    n=sum(p); best=None
    # largest B partition dominated by p
    def dom(a,b):
        s=t=0
        for i in range(max(len(a),len(b))):
            s+=a[i] if i<len(a) else 0; t+=b[i] if i<len(b) else 0
            if t>s: return False
        return True
    c=[q for q in parts(n) if okB(q) and dom(p,q)]
    for q in c:
        if all(dom(q,r) for r in c): return q
def dual(lam): p=list(lam); p[0]+=1; return tuple(tr(collB(p)))
def dimC(lam): t=tr(lam); n=sum(lam); return (n*(n+1)//2-(sum(x*x for x in t)+sum(1 for x in lam if x%2))//2)
def chain(lam):
    N=sum(lam)+1; r=dual(lam); w=[0]*(N+1)
    for a in r: w[a]+=1
    v=[sum(F(min(i,j)*(N-max(i,j)),N)*w[j] for j in range(1,N)) for i in range(1,N)]
    assert all(x.denominator==1 for x in v); return r,w[1:N],[int(x) for x in v]
if __name__=='__main__':
    for n in (2,3,4,5):
        for lam in sorted([p for p in parts(2*n) if okC(p) and p[0]>1],key=dimC):
            r,w,v=chain(lam); D=dimC(lam)//2; rk=sum(x//2 for x in v)
            s=[]
            for h,(x,f) in enumerate(zip(v,w),1): s.append(('Sp(%d)'%(x//2) if h%2 else 'SO(%d)'%x)+(('[SO(%d)]'%f if h%2 else '[Sp(%s)]'%(f//2 if f%2==0 else str(f)+'/2')) if f else ''))
            print('sp(%d) %-18s D=%2d %s rho=%s  %s'%(n,'.'.join(map(str,lam)),D,'special' if rk==D else 'rank %d'%rk,r,' - '.join(s)))
