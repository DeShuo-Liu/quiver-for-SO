"""int_O(k) dmu(y) T_l(y)  =  t^(sum_(i<j) l_i-l_j) if all l_i are even, and 0 otherwise.   T_l: Hall-Littlewood function of U(k), dmu = Haar measure of O(k) times det(1-t^2 Ad)."""
from check_integral import *
def comp(k,M):
    """the two components of O(k): eigenvalues, free angles and Haar measure times 1/PE[t^2 adjoint]"""
    out=[]
    for s in (1,-1):
        if k%2: r=k//2; fix=[s]
        else: r=k//2 if s>0 else k//2-1; fix=[] if s>0 else [1,-1]
        y=grid(r,M) if r else []; one=np.ones(M**r,complex); ev=[b for a in y for b in (a,1/a)]+[f*one for f in fix]
        m=one/(2**r*math.factorial(r)); 
        if k%2==0 and s>0 and r: m=m*2                                           # Weyl group of D_r
        ad=[ev[i]*ev[j] for i in range(k) for j in range(i+1,k)]                 # weights of Lambda^2
        for i in range(r):
            for j in range(i+1,r):
                for a in (y[i]*y[j],y[i]/y[j]): m=m*(1-a)*(1-1/a)
            if k%2: m=m*(1-s*y[i])*(1-s/y[i])
            elif s<0: m=m*(1-y[i]**2)*(1-y[i]**-2)
        for a in ad: m=m*(1-q*a)
        out.append((ev,m/2))
    return out
if __name__=='__main__':
    for k,L in ((1,[(0,),(1,),(2,)]),(2,[(0,0),(1,0),(1,1),(2,0),(3,1),(4,2)]),(3,[(0,0,0),(1,1,0),(2,0,0),(1,1,1),(2,1,1),(4,2,0),(2,2,0)]),(4,[(0,0,0,0),(1,1,0,0),(2,0,0,0),(2,1,1,0),(2,2,0,0),(4,2,2,0),(1,1,1,1)])):
        P=comp(k,48)
        for l in L:
            I=sum((m*TU(l,ev)).mean() for ev,m in P); e=t**sum(a-b for a,b in itertools.combinations(l,2)) if all(a%2==0 for a in l) else 0
            print('O(%d) l=%-14s %s   %.10g  %.10g'%(k,l,'equal' if abs(I-e)<1e-9*max(e,1e-5) else 'DIFFERENT',I.real if abs(I)>1e-15 else 0,e))
