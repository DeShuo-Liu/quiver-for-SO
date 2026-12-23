"""Coulomb limit of Sp(r)_k x SO(2R)_{-2k} with a twisted half-hyper in the bifundamental, flux by flux.
Nothing is assumed about the two fluxes: for every pair (m,n) the gauge integral is done on a grid.
Exponents: t^(2 R_C).  R_H of the bare monopole must vanish in this limit."""
import numpy as np, itertools, sys
from collections import Counter
def vec(m,typ):          # sum over positive roots |alpha(m)|
    r=len(m); v=sum(abs(m[i]-m[j])+abs(m[i]+m[j]) for i in range(r) for j in range(i+1,r))
    return v+(2*sum(map(abs,m)) if typ=='c' else 0)
def RH2(m,n):            # 2 R_H of the bare monopole
    tw=sum(abs(a*x+b*y) for x in m for y in n for a in (1,-1) for b in (1,-1))   # half-hyper: R_H = 1/4 sum |w|
    return tw/2-vec(m,'c')-vec(n,'d')
def integral(m,n,k,K):
    """coefficients of t^0..t^K of the gauge integral over the residual group"""
    r,R=len(m),len(n); N=2*K+8*k*max([1]+[abs(x) for x in m+n])+9 if r+R<=3 else K+4*k*max([1]+[abs(x) for x in m+n])+7
    N=int(min(N,{2:81,3:61,4:29,5:19,6:13}[r+R]))
    g=np.exp(2j*np.pi*np.arange(N)/N); Z=np.meshgrid(*([g]*(r+R)),indexing='ij'); z,w=Z[:r],Z[r:]
    meas=np.ones(Z[0].shape,complex); W=1
    def group(x,f,typ):
        nonlocal meas
        a=len(x)
        rts=[]
        for i in range(a):
            for j in range(a):
                if i<j:
                    for s in (1,-1):
                        rts.append((x[i]*x[j]**s,f[i]+s*f[j])); rts.append((x[i]**-1*x[j]**-s,f[i]+s*f[j]))
            if typ=='c': rts+= [(x[i]**2,2*f[i]),(x[i]**-2,2*f[i])]
        for y,fl in rts:
            if fl==0: meas=meas*(1-y)
        c=Counter(abs(v) for v in f); o=1
        for v,q in c.items():
            fac=int(np.prod(range(1,q+1)))
            if v: o*=fac
            else: o*=fac*(2**q if typ=='c' else 2**(q-1))
        return o
    W=group(z,m,'c')*group(w,n,'d')
    for i in range(r): meas=meas*z[i]**(2*k*m[i])
    for j in range(R): meas=meas*w[j]**(-2*k*n[j])
    # zero modes of the twisted half-hyper
    ch=[]
    for i in range(r):
        for j in range(R):
            for a in (1,-1):
                for b in (1,-1):
                    if a*m[i]+b*n[j]==0: ch.append(z[i]**a*w[j]**b)
    ser=[np.ones(Z[0].shape,complex)]+[np.zeros(Z[0].shape,complex) for _ in range(K)]
    for y in ch:
        for q in range(1,K+1): ser[q]=ser[q]+y*ser[q-1]
    return [round((meas*s).mean().real/W,6) for s in ser],N
def PD(n,K):
    c=Counter(abs(x) for x in n); d=[]
    for v,q in c.items(): d+=[2*j for j in range(1,q+1)] if v else [4*j for j in range(1,q)]+[2*q]
    s=[1]+[0]*K
    for e in d:
        for i in range(e,K+1): s[i]+=s[i-e]
    return s
def PC(n,K):
    c=Counter(abs(x) for x in n); d=[]
    for v,q in c.items(): d+=[2*j for j in range(1,q+1)] if v else [4*j for j in range(1,q+1)]
    s=[1]+[0]*K
    for e in d:
        for i in range(e,K+1): s[i]+=s[i-e]
    return s
if __name__=='__main__':
    for r,R,k,B,K in ((1,1,1,3,6),(1,1,2,2,8),(2,2,1,2,8),(2,2,2,1,8),(1,2,1,2,6),(2,3,1,1,6)):
        bad=0;cnt=0;neg=0;nz=0
        ms=[m for m in itertools.product(range(B,-1,-1),repeat=r) if all(m[i]>=m[i+1] for i in range(r-1))]
        ns=[n for n in itertools.product(*([range(B,-1,-1)]*(R-1)+[range(B,-B-1,-1)])) if all(n[i]>=abs(n[i+1]) for i in range(R-1))]
        for m in ms:
            for n in ns:
                rh=RH2(m,n); neg+= rh<0
                if rh>0: continue
                cnt+=1
                I,N=integral(m,n,k,K)
                match=(sorted(map(abs,n))==sorted(list(m)+[0]*(R-r)))
                if match:
                    lead=2*k*sum(m); P=(PD if R==r else PC)(m,K); exp=[0]*(K+1)
                    for i in range(K+1):
                        if i>=lead: exp[i]=P[i-lead]
                else: exp=[0]*(K+1)
                if max(abs(a-b) for a,b in zip(I,exp))>1e-4: bad+=1; print('  differs',m,n,I,exp,N)
                nz+=match
        print('Sp(%d)_%d x SO(%d)_%d: %d flux pairs with R_H=0, %d of them equal fluxes, negative R_H: %d, disagreements with the closed form: %d'%(r,k,2*R,-2*k,cnt,nz,neg,bad),flush=True)
