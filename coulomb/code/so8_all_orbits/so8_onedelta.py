"""One function Delta for all orbits of so(8): 2 Delta of every SO/Sp chain is that of T[SO(8)] with the missing fluxes set to zero."""
from so8_all import *
full=[d(1),c(1),d(2),c(2),d(3),c(3,8)]; fe=chain(full)
for lam,name,q,e,opt in TABLE:
    if not name.startswith('chain'): continue
    s,_=setup(q,e,(0,)*len(q)); bad=n=0
    for k in states(q): n+=1; bad+=energy(q,e,s,k)!=energy(full,fe,[1]*6,tuple(k)+(0,)*(6-len(k)))
    print('%-9s %-62s ranks %s  %d states, %d differ'%(''.join(map(str,lam)),show(q,e),[r for _,r,_ in q]+[0]*(6-len(q)),n,bad))
