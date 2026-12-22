"""Mixed quiver U(1)-U(2)-U(3) => C1 - D1 (U(3) long).  Edge U(3)-C1: full hyper in (3 x det^-1, 2), doubled:
   2Delta = sum_k |sigma + xi_k| + |sigma - xi_k|,  xi_k = 2 x_k - (x1+x2+x3)  [variants selectable]."""
import numpy as np, itertools, sys
N=int(sys.argv[1]); B=int(sys.argv[2]); variant=sys.argv[3] if len(sys.argv)>3 else 'det'
L0=2*N+1
L=L0+8*B
def geom(poly,d):
    out=poly.copy()
    for i in range(d,len(out)): out[i]+=out[i-d]
    return out
def dress(fl):
    degs=[]
    for v in set(fl): degs+=list(range(1,fl.count(v)+1))
    return degs
def lat(k,B):
    return [p for p in itertools.product(range(-B,B+1),repeat=k) if all(p[i]>=p[i+1] for i in range(k-1))]
l1=lat(1,B); l2=lat(2,B); l3=lat(3,B)
tot=np.zeros(L0,dtype=object)
for x in l3:
    tail=np.zeros(L,dtype=object)
    for b in l2:
        e2=-2*abs(b[0]-b[1])+sum(abs(bi-xi) for bi in b for xi in x)
        for a in l1:
            e=e2+sum(abs(a[0]-bi) for bi in b)
            if 0<=e<L:
                q=np.zeros(L,dtype=object); q[e]=1
                for d in dress(list(a))+dress(list(b)): q=geom(q,2*d)
                tail+=q
    ex=-2*(abs(x[0]-x[1])+abs(x[0]-x[2])+abs(x[1]-x[2]))
    X=sum(x)
    if variant=='det': xi=[2*xk-X for xk in x]
    elif variant=='plain': xi=[2*xk for xk in x]
    elif variant=='single': xi=[xk-X/2 for xk in x]
    leg=np.zeros(L,dtype=object)
    Bs=4*B+2
    for s2 in range(0,2*Bs+1):          # sigma = s2/2 ; keep those with integer weights
        sg=s2/2
        if any(abs((sg+xk)-round(sg+xk))>1e-9 for xk in xi): continue
        for r2 in range(-2*Bs,2*Bs+1):
            rho=r2/2
            if abs((sg+rho)-round(sg+rho))>1e-9: continue
            e=sum(abs(sg+xk)+abs(sg-xk) for xk in xi)-4*sg+abs(sg+rho)+abs(sg-rho)
            e=int(round(e))
            if e<0: raise SystemExit('negative leg')
            if e<L:
                q=np.zeros(L,dtype=object); q[e]=1
                q=geom(q,2); q=geom(q,2 if sg>0 else 4)
                leg+=q
    O=-ex
    big=np.convolve(tail,leg)          # exponents 0..2L-2, true exponent = index + ex
    if any(big[:O]): raise SystemExit('negative total exponent')
    full=np.zeros(L0,dtype=object)
    seg=big[O:O+L0]; full[:len(seg)]=seg
    for d in dress(list(x)): full=geom(full,2*d)
    tot+=full
print(variant,[int(c) for c in tot[0::2]],'odd powers',[int(c) for c in tot[1::2] if c])
print('ref so9 [1,36,621,6776]')
