"""Every quiver of quivers.json: the charges of the 78 operators at t^2 under the topological symmetry of the U(r) and SO(2) nodes are the roots of sp(6) on a subtorus, and with this embedding the
series of the quiver with charges is the character of the functions on the closure (of its normalisation), at a random point modulo a prime.  usage: python3 check_charges.py [K]  through t^(2K), default 3"""
from sp6 import *
from charges import refined
K=int(sys.argv[1]) if len(sys.argv)>1 else 3; bad=n=0
for r in load():
    for i,q in enumerate(r['quivers']):
        N,E=as_c(q['N'],q['E']); res,ch,cur=refined(r['lam'],N,E,q['sh'],K); n+=1; bad+=res!='ok'
        print('%-26s no. %d  %d operators at t^2, %d nodes with charges, %s through t^%d'%(short(r['lam']),i+1,sum(cur.values()),len(ch),res,2*K),flush=True)
print(n,'quivers,',bad,'with a difference')
