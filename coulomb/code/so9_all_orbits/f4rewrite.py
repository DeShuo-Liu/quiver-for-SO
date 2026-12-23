"""The quiver U(1)-U(2)-U(3)=>Sp(1)-SO(2) is the affine F4 quiver U(1)-U(2)-U(3)=>U(2)-U(1) with its decoupled U(1) removed symmetrically.
Affine F4: shifting the fluxes of the long nodes by c and of the short nodes by 2c changes nothing.  With c = -(q1+q2)/4 the short U(2) has fluxes (a,-a),
which is an Sp(1) with a = (q1-q2)/2, and the end U(1) becomes an SO(2) with flux p-(q1+q2)/2.  Every term of Delta and every dressing factor is unchanged.
Checked here:  1. term by term on random fluxes;  2. the sum over the affine F4 lattice with q1+q2 even is the orbit (2^4,1), and with all q it is min F4."""
import random
from so9_all import *
def D2(nodes,edges,fl):                                                    # 2 Delta for one flux
    A=lambda P:np.array([P]); e=0
    for (T,r,f),m in zip(nodes,fl):
        v=0
        for i in range(r):
            for j in range(i+1,r): v-=2*abs(m[i]-m[j])+(0 if T=='u' else 2*abs(m[i]+m[j]))
        e+=v+(f-{'u':0,'d':0,'b':2,'c':4}[T])*sum(map(abs,m))
    for i,k in enumerate(edges): e+=int(edge(A(fl[i]),nodes[i][0],A(fl[i+1]),nodes[i+1][0],k)[0,0])
    return e
F=[u(1),u(2),u(3),u(2),u(1)]; M=[u(1),u(2),u(3),c(1),d(1)]; rng=random.Random(1); bad=0
for _ in range(20000):
    fl=[[4*rng.randint(-5,5) for _ in range(r)] for _,r,_ in F]           # fluxes times 4
    s=sum(fl[3])//4; new=[[x-s for x in m] for m in fl[:3]]+[[(fl[3][0]-fl[3][1])//2],[fl[4][0]-2*s]]
    bad+=D2(F,'-->-',fl)!=D2(M,'-->-',new)
print('2 Delta of the affine F4 quiver and of U(1)-U(2)-U(3)=>Sp(1)-SO(2): %d of 20000 random fluxes differ'%bad)
import so9_all as S
K=5; base=S.node; Q=[u(1),u(2),u(3),u(2,1)]
def filt(par):
    def node(T,r,f,s,B,K,refl=False):
        P,V,C=base(T,r,f,s,B,K,refl)
        if (T,r,f)==('u',2,1) and par is not None:
            k=(P.sum(1)//2)%2==par; P,V,C=P[k],V[k],C[k]
        return P,V,C
    return node
sh=[(0,0,0,0),(1,1,1,0)]; res={}
for name,par,shifts in [('all q, long nodes integer and half-odd',None,sh),('q1+q2 even, long nodes integer and half-odd',0,sh),('q1+q2 odd, long nodes integer and half-odd',1,sh),('all q, long nodes integer only',None,sh[:1])]:
    S.node=filt(par); res[name]=S.hilbert(Q,'-->',K,shifts=shifts); print('%-50s'%name,res[name])
S.node=base; print('%-50s'%'U(1)-U(2)-U(3)=>Sp(1)-SO(2) of the table',S.hilbert(M,'-->-',K,shifts=[(0,0,0,0,0),(1,1,1,0,0)])); print('%-50s'%'orbit (2^4,1)',list(hseries('so',(2,2,2,2,1),K)))
