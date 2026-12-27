"""fourfold covers: orbits of sp(n) with two different even parts.  The ring of functions is the sum of the four characters: orbit + (each double cover - orbit)."""
import sys,json
import os; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
from gqpy import *
from local2 import kp
C={}
for f in ('cov3','cov4','cov5'):
    for k,v in json.load(open(f+'.json')).items(): C[k]=(v['points'],[x for s in v['series'] for x in (s,0)][:-1])
for f in ('covodd3','covodd4','covodd5'):
    for k,v in json.load(open(f+'.json')).items(): C[k]=(v['points'],v['tseries'])
def ramslices(lam):
    """codimension-two slices of the cover with K' = product of the SO(r_p) and Sp(r_p): every degeneration (n+c,c)->(n+c-2,c+2), n and c even, is ramified"""
    out=[]
    for t,mu in sorted(kp('sp',lam)):
        a=list(lam); b=list(mu); eps='sp'; c=0
        while a and b and a[0]==b[0]: a=a[1:]; b=b[1:]
        while len(a)==len(b): a=[x-1 for x in a if x>1]; b=[x-1 for x in b if x>1]; eps={'so':'sp','sp':'so'}[eps]; c+=1
        n=sum(a)
        if eps=='sp' and len(a)==1: assert c%2==0; out.append((mu,'smooth' if n==2 else 'A%d'%(n-3)))
        else: out.append((mu,t))
    return out
out={}
for name in sorted({k.split('~')[0] for k in C},key=lambda k:(k[2],NS[k][0])):
    lam=tuple(int(x) for x in name.split('_')[1].split('.')); ev=sorted({p for p in lam if p%2==0})
    if len(ev)<2: continue
    c=[k for k in C if k.split('~')[0]==name]; o=orbs(name)
    if len(c)!=3: print(name,'covers known:',c); continue
    so=series(name,5); so=[x for s in so for x in (s,0)][:-1]
    even=[k for k in c if '~c' not in k]; assert len(even)==1,c
    L=min(len(C[k][1]) for k in c); ts=[sum(C[k][1][i] for k in c)-2*so[i] for i in range(L)]; pts=[(sum(C[k][0][i] for k in c)-2*o[i])%P for i in (0,1)]
    uf=sum(1 for p in ev if lam.count(p)==2); key=even[0]+'~4'
    out[key]=dict(D=NS[name][0],points=pts,tseries=ts,uf=uf); print('%-22s D=%d uf=%d t-series %s   slices %s'%(key,NS[name][0],uf,ts,ramslices(lam)))
json.dump(out,open('cov22.json','w'))
