"""(2^2,1^(2n-4)) of sp(n): rule 1 (chain of 2n-1 nodes U(1), with the common reflection m -> -m) against rule 2, for all t and with all charges x_1..x_n.
Without the reflection the chain is the minimal orbit of sl(2n); the trace of the reflection is (1+t^2) prod_j 1/((1-t^2 x_j^2)(1-t^2/x_j^2)).
On the side of rule 2 the same two functions are  integer + half-odd  and  integer - half-odd,  where half-odd means the fluxes of the last node."""
import sys,random
import levelsum as L; from levelsum import total,inv,P,ROOT
def chainsum(n,t,x):
    """sum over the 2n-1 fluxes of the U(1) chain with |f_1-m_1/2|..., charges x_j at the nodes T_1, written as sl(2n) Hilbert series of the minimal orbit: sum_k t^(2k) chi_{k theta}; computed with the same engine"""
    N=[('u',1,1 if i in (0,2*n-2) else 0,0) for i in range(2*n-1)]; E=[(i,i+1,'-') for i in range(2*n-2)]
    # the charge x_j^2 multiplies the flux of the j-th node T_1 (nodes 0,2,4,...); f_j is measured from (m_{j-1}+m_j)/2: f = F - (m_{j-1}+m_j)/2
    def ext(z,s):
        v=[(a-b)/si for (a,b),si in zip(z,s)]; out=[]
        for j in range(n):
            f=2*v[2*j]; f-=v[2*j-1] if j else 0; f-=v[2*j+1] if j<n-1 else 0; out.append(f)
        return out
    return total(N,E,[(0,)*(2*n-1)],ext,t,x)
def rule2(n,t,x,half):
    """U(1)-U(2)[1]-U(2)-...-U(2) <= U(2)"""
    N=[('u',1,0,0),('u',2,1,0)]+[('u',2,0,0)]*(n-2); E=[(i,i+1,'-') for i in range(n-2)]+[(n-1,n-2,'>')]
    if n==2: N=[('u',1,0,0),('u',2,2,0)]; E=[(1,0,'>')]
    def ext(z,s):
        v=[(a-b)/si for (a,b),si in zip(z,s)]; out=[]
        # simple roots x_i/x_{i+1} (i<n) and x_n^2
        for j in range(n):
            f=v[j]*(2 if j==n-1 else 1); f-=v[j-1] if j else 0; out.append(f)
        return out
    from fractions import Fraction as Fr
    return total(N,E,[tuple([0]*(n-1)+[Fr(1,2) if half else 0])],ext,t,x)
if __name__=='__main__':
    for n in [int(a) for a in sys.argv[1:]] or [2,3,4,5,6]:
        rnd=random.Random(3); ok=[]
        for _ in range(2):
            ROOT[0]=rnd.randrange(2,P); t=pow(ROOT[0],12,P); x=[rnd.randrange(2,P) for _ in range(n)]; c=chainsum(n,t,x); i,h=rule2(n,t,x,0),rule2(n,t,x,1); m=(1+t*t)%P
            for y in [pow(y,12,P) for y in x]: m=m*inv(1-t*t%P*y%P*y%P)%P*inv(1-t*t%P*inv(y*y%P)%P)%P                # the engine uses the 12th power of its arguments as fugacities
            ok.append((c==(i+h)%P,m==(i-h)%P))
        print('sp(%d)  chain without reflection = integer + half-odd: %s    trace of the reflection = integer - half-odd: %s'%(n,all(a for a,b in ok),all(b for a,b in ok)),flush=True)
