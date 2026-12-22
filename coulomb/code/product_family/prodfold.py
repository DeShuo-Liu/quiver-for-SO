"""Folded forked quivers  T[SO(4k)] - d_2k - c_2k[b0] - (b_2k - c_2k)^(m-1) - b_2k => c_k[b0]   (m>=1)
   and for m=0  T[SO(4k)] - d_2k => c_k[2 b0]  (arXiv:2111.00026).
   Conjecture: Coulomb branch = O_(2^2k,1^(2m+1)) of so(4k+2m+1)  x  O_(2^2k,1^(2m+2)) of so(4k+2m+2).
   usage: prodfold.py k m N B [unfold]"""
import sys, itertools
from ospdp import hs
from refs import orbit
k,m,N,B=map(int,sys.argv[1:5]); unfold=len(sys.argv)>5
t=[]; 
for j in range(1,2*k): t+=['d%d'%j,'c%d'%j]
t+=['d%d'%(2*k)]; e=[(i,i+1) for i in range(len(t)-1)]; fl=[0]*len(t)
if m>=1:
    t+=['c%d'%(2*k)]; fl+=[1]; e+=[(len(t)-2,len(t)-1)]
    for q in range(m-1):
        t+=['b%d'%(2*k),'c%d'%(2*k)]; fl+=[0,0]; e+=[(len(t)-3,len(t)-2),(len(t)-2,len(t)-1)]
    t+=['b%d'%(2*k)]; fl+=[0]; e+=[(len(t)-2,len(t)-1)]
last=len(t)-1; nb=1 if m>=1 else 2
if unfold:
    t+=['c%d'%k,'c%d'%k]; fl+=[nb,nb]; e+=[(last,last+1),(last,last+2)]
else:
    t+=['c%d'%k]; fl+=[nb]; e+=[(last,last+1,2)]
n=len(t); print(' '.join(x+('[%d]'%f if f else '') for x,f in zip(t,fl)),' rank',sum(int(x[1:]) for x in t),flush=True)
def mul(a,b,K): return [sum(a[i]*b[j-i] for i in range(j+1)) for j in range(K+1)]
K=N//2
if unfold: tgt=mul(orbit(4*k+2*m+2,k,K),orbit(4*k+2*m+2,k,K),K)
else: tgt=mul(orbit(4*k+2*m+1,k,K),orbit(4*k+2*m+2,k,K),K)
# sectors: the long part may be integer or half-odd unless it contains b nodes or odd boxes; short side integer
tot=None
for s in ((0,1) if m==0 else (0,)):
    sh=[0.5*s]*(n-1)+[0.0] if not unfold else [0.5*s]*n
    Bs=[B]*(n-1)+[2*B] if not unfold else [B]*n
    r=hs(t,e,fl,N=N,B=B,shifts=sh,Bs=Bs)
    print('  sector',s,r,flush=True)
    if s==0 and isinstance(r,list) and not any(r[1::2]): tot=r[0::2]     # the half-odd sector (m=0 only) is a double cover, not added
print('  quiver',tot); print('  target',tgt,'MATCH' if tot==tgt else 'DIFFERENT')
