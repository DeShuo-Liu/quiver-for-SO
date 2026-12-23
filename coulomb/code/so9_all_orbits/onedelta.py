"""One function Delta for all orbits: 2 Delta of every SO/Sp chain is that of T[Sp(4)] with the missing fluxes set to zero."""
from exact import *
full=[('d',1,0),('c',1,0),('d',2,0),('c',2,0),('d',3,0),('c',3,0),('d',4,8)]
for lam,q,e,opt in TABLE:
    e=e or o(q)
    if any(T=='u' for T,_,_ in q): continue
    sh=opt.get('shifts',[(0,)*len(q)])[0]; s,_=setup(q,e,sh); sf=[1]*7; bad=0; n=0
    for k in states(q):
        a=energy(q,e,s,k)                                                  # per unit of the scaled flux
        K=tuple(k)+(0,)*(7-len(k)); n+=1; bad+=a!=energy(full,o(full),sf,K)
    print('%-22s %-72s ranks %s  %d states, %d differ'%(lam,show(q,e),[r for _,r,_ in q]+[0]*(7-len(q)),n,bad))
