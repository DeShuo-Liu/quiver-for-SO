"""Every quiver of quivers.json: the charges of the operators at t^2 under the topological symmetry of the U(r) and SO(2) nodes are the roots of sp(n) on a subtorus, and with this
embedding the series of the quiver with charges is the character of the functions on the closure (of its normalisation), at a random point modulo 2^31-1.  usage: python3 check_charges.py [processes]"""
import sys
from multiprocessing import Pool
from charges import refined
from quivers import load
def as_c(N,E):
    """SO(2r+1) with box f = Sp(r) with box f+2, the box of each neighbour is raised by one"""
    N=[list(x) for x in N]
    for i,(T,r,f) in enumerate(N):
        if T=='b':
            N[i]=['c',r,f+2]
            for a,b,s in E:
                if i in (a,b): assert s=='-'; N[b if a==i else a][2]+=1
    return [tuple(x) for x in N],E
def job(a):
    n,lam,i,q=a; K=4 if n<5 else 3; N,E=as_c(q['N'],q['E']); r,ch,cur=refined(lam,N,E,q['sh'],K)
    return n,lam,i,r,len(ch),sum(cur.values()),2*K
if __name__=='__main__':
    J=[(r['n'],r['lam'],i,q) for r in load() for i,q in enumerate(r['quivers']) if q['kind']!='exchange']; bad=0
    with Pool(int(sys.argv[1]) if len(sys.argv)>1 else 4) as p:
        for n,lam,i,r,c,d,K in p.imap(job,J):
            bad+=r not in ('ok','no charges'); print('sp(%d) %-18s no. %d  %d operators at t^2, %s'%(n,str(lam).replace(' ','').replace(',)',')'),i+1,d,'no U(r) or SO(2) node' if r=='no charges' else 'characters %s through t^%d (%d charged nodes)'%('agree' if r=='ok' else r,K,c)),flush=True)
    print(len(J),'quivers,',bad,'with a difference')
