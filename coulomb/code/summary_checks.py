"""Earlier checks of single quivers of the two notes; formula_note/run_all.sh runs some of them again.
   usage: python3 summary_checks.py name [N] [B]"""
import sys, fractions
from ospdp import hs, add
Fr=fractions.Fraction
def dimB(n,lam):
    rho=[Fr(2*(n-i)-1,2) for i in range(n)]; l=[Fr(x) for x in lam]; num=1; den=1
    for i in range(n):
        num*=(l[i]+rho[i]); den*=rho[i]
        for j in range(i+1,n):
            num*=(l[i]+rho[i]-l[j]-rho[j])*(l[i]+rho[i]+l[j]+rho[j]); den*=(rho[i]-rho[j])*(rho[i]+rho[j])
    return int(num/den)
def dimD(n,lam):
    rho=[Fr(n-1-i) for i in range(n)]; l=[Fr(x) for x in lam]; num=1; den=1
    for i in range(n):
        for j in range(i+1,n):
            num*=(l[i]+rho[i]-l[j]-rho[j])*(l[i]+rho[i]+l[j]+rho[j]); den*=(rho[i]-rho[j])*(rho[i]+rho[j])
    return int(num/den)
def minso(N,K):
    n=N//2
    f=dimB if N%2 else dimD
    return [f(n,[k,k]+[0]*(n-2)) for k in range(K+1)]
REF={'so9':[1,36,621,6776,53160,324648],'so10':[1,45,980,13584,135540],'so11':[1,55,1474,25233,310970,2965710],
     'so12':[1,66,2133,44121,656667],'F4':[1,52,1053,12376,100776,627912]}
def orb3(N,K):
    """closure of the orbit [3,1^(N-3)] of so(N): decomposable bivectors with tr X^2 = 0,
       series (1-t^4) sum_k dim S_(k,k)(C^N) t^(2k)  (hook content formula)"""
    def s(k):
        if k<0: return 0
        num=1; den=1
        for j in range(k):
            num*=(N+j)*(N-1+j); den*=(k-j+1)*(k-j)
        return int(Fr(num,den))
    return [s(k)-s(k-2) for k in range(K+1)]
def even(v): return v[0::2] if isinstance(v,list) else v
def report(name,secs,ref,N):
    tot=add(*[s for s in secs.values()])
    ok = even(tot)==ref[:N//2+1] and not any(tot[1::2])
    print(name); 
    for k,v in secs.items(): print('   sector',k,even(v))
    print('   sum   ',even(tot)); print('   target',ref[:N//2+1],'MATCH' if ok else 'DIFFERENT',flush=True)
def run(t,e,f,N,B,patterns,Bs=None):
    out={}
    for nm,half in patterns.items():
        sh=[0.5 if i in half else 0.0 for i in range(len(t))]
        out[nm]=hs(t,e,f,N=N,B=B,Bs=Bs,shifts=sh)
    return out
def chain(n):
    t=['d1','c1']; e=[(0,1)]; f=[0,1]
    for i in range(n-3):
        t+=['b1','c1']; m=len(t); e+=[(m-3,m-2),(m-2,m-1)]; f+=[0,0]
    f[-1]+=1; last=len(t)-1; L=last+1
    return t,e,f,last,L
if __name__=='__main__':
    name=sys.argv[1]; N=int(sys.argv[2]) if len(sys.argv)>2 else 6; B=int(sys.argv[3]) if len(sys.argv)>3 else 3
    if name=='b3star':
        t=['c1','d1','d1','d1']; e=[(0,1),(0,2),(0,3,2)]
        report('b3 star c1(d1)(d1)=>d1',run(t,e,None,N,B,{'int':[], 'long half':[0,1,2]},Bs=[B,B,B,2*B]),minso(7,N//2),N)
    if name.startswith('chain'):
        n=int(name[5:]); t,e,f,last,L=chain(n)
        t=t+['c1','d1']; e=e+[(L,last,2),(L,L+1,2)]; f=f+[0,0]
        Bs=[2*B]*len(t); Bs[L]=B
        report('chain b%d: %s %s flav %s'%(n,t,e,f),run(t,e,f,N,B,{'int':[], 'N half':[L]},Bs=Bs),minso(2*n+1,N//2),N)
    if name.startswith('unfold'):
        n=int(name[6:]); t,e,f,last,L=chain(n)
        t=t+['c1','d1','d1']; e=e+[(L,last,2),(L,L+1),(L,L+2)]; f=f+[0,0,0]
        Bs=[2*B]*len(t); Bs[L]=B; Bs[L+1]=B; Bs[L+2]=B
        report('unfolded chain -> min d%d'%(n+1),run(t,e,f,N,B,{'int':[], 'long half':[L,L+1,L+2]},Bs=Bs),minso(2*n+2,N//2),N)
    if name=='b5star':
        t=['d2','c1','d1','c1','d1','c1','d1']; e=[(0,1),(1,2),(0,3),(3,4),(0,5),(5,6,2)]
        report('b5 star',run(t,e,None,N,B,{'int':[], 'long half':[0,1,2,3,4,5]},Bs=[B]*6+[2*B]),minso(11,N//2),N)
    if name=='b4two':
        t=['c1','d2','c1','d1','d1']; e=[(0,3,2),(0,1),(1,2,2),(2,4)]
        report('b4: d1 <= c1 - d2 => c1 - d1',run(t,e,None,N,B,{'int':[], 'c1,d2 half':[0,1]},Bs=[B,B,2*B,2*B,2*B]),minso(9,N//2),N)
    if name=='b4simple':
        t=['d1','c1','d2','c1','d1']; e=[(0,1),(1,2),(2,3),(3,4)]; f=[0,0,2,0,0]
        s=run(t,e,f,N,B,{'int':[], 'all half':[0,1,2,3,4]})
        report('b4: d1 - c1 - d2[2] - c1 - d1',s,minso(9,N//2),N)
        report('same quiver, integer sector only, against the orbit [3,1^5] of so8',{'int':s['int']},orb3(8,N//2),N)
    if name=='b4cc':
        t=['c1','c1','d1','c1','c1','d1']; e=[(0,4,2),(1,0,2),(1,2),(2,3),(3,5)]; f=[0,0,0,2,4,0]
        report('b4: d1 - c1[2] - d1 - c1 => c1 => c1[4]',run(t,e,f,N,B,{'int':[], 'top half':[1,2,3,5]},Bs=[2*B,B,B,B,4*B,B]),minso(9,N//2),N)
    if name=='b3d2':
        t=['c1','d2','d1']; e=[(1,0,2),(0,2)]; f=[0,2,0]
        s=run(t,e,f,N,B,{'int':[], 'd2 half':[1]},Bs=[2*B,B,2*B])
        report('b3: d2[2] => c1 - d1',s,minso(7,N//2),N)
        report('same quiver, integer sector only, against the orbit [3,1^3] of so6',{'int':s['int']},orb3(6,N//2),N)
    if name=='b3dd':
        t=['c1','d1','d2']; e=[(1,0,2),(2,0,2)]; f=[0,0,2]
        report('b3: d1 => c1 <= d2[2]',run(t,e,f,N,B,{'int':[], 'd1 half':[1],'d2 half':[2],'both half':[1,2]},Bs=[2*B,B,B]),minso(7,N//2),N)
    if name=='so11':
        t=['d1','c1','d2','c2','d3','c1','c1','d1']; e=[(0,1),(1,2),(2,3),(3,4),(4,5),(4,6,2),(6,7)]
        report('so11 star',run(t,e,None,N,B,{'int':[], 'long half':[0,1,2,3,4,5]},Bs=[B]*6+[2*B,2*B]),REF['so11'],N)
    if name=='so9':
        t=['d1','c1','d2','d2','c1','d1']; e=[(0,1),(1,2),(2,3,1,'nz'),(3,4),(4,5)]
        s=run(t,e,None,N,B,{'int':[], 'all half':[0,1,2,3,4,5]})
        report('so9 approx quiver, integer lattice',{'int':s['int']},REF['so9'],N)
        report('same quiver, integer + all half',s,REF['F4'],N)
    if name.startswith('sochain'):
        n=int(name[7:])
        t=['d1','c1','d2']+['b2']*n+['d2','c1','d1']; L=len(t)
        e=[(0,1),(1,2)]+[(i,i+1,1,'nz') for i in range(2,2+n+1)]+[(L-3,L-2),(L-2,L-1)]
        report('D1-C1-D2 ~ (B2 ~)^%d D2-C1-D1'%n,run(t,e,None,N,B,{'int':[]}),REF['so%d'%(n+9)],N)
    if name.startswith('minchain'):
        n=int(name[8:])
        t=['d1']+['b1']*n+['d1']; e=[(i,i+1,1,'nz') for i in range(n+1)]
        report('D1 ~ (B1 ~)^%d D1'%n,run(t,e,None,N,B,{'int':[]}),minso(n+5,N//2),N)
