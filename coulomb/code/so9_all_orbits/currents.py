"""Why so(9): the states with Delta = 1.  For the chains of SO and Sp nodes, list the level sets k (numbers of non-zero unit fluxes per node) with Delta = 1."""
from exact import *
for lam,q,e,opt in TABLE:
    e=e or o(q)
    if any(T=='u' for T,_,_ in q): continue
    tot=0; txt=[]
    for sh in opt.get('shifts',[(0,)*len(q)]):
        s,step=setup(q,e,sh)
        S=states(q); E={k:energy(q,e,s,k) for k in S}                      # 8 Delta per scaled level; a flux +-1 of a node with s=1 has 2 scaled levels
        info=[]
        lv=2 if not any(sh) and max(s)==1 else None
        if lv is None: continue
        one=[k for k in S if E[k]*2==8]
        iv=[k for k in one if set(k)<={0,1} and ''.join(map(str,k)).strip('0').count('0')==0]
        n=len(q); ends=(q[0][0]=='d' and q[0][1]==1)+(q[-1][0]=='d' and q[-1][1]==1)
        mult=sum((2 if (q[0][:2]==('d',1) and k[0]) else 1)*(2 if (q[-1][:2]==('d',1) and k[-1]) else 1) for k in one)
        print('%-22s %-72s %d nodes, %d SO(2) ends; Delta=1: %d states, all intervals: %s, with signs %d, + %d Casimirs = %d; smallest Delta %s'%(lam,show(q,e),n,ends,len(one),len(iv)==len(one),mult,ends,mult+ends,min(v for k,v in E.items() if v)*2/8))
