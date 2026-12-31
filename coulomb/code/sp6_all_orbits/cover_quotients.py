"""cover_quotients.py [K]   Z2 quotients of the quivers whose Coulomb branch is a double cover of an orbit closure of sp(6) (search/cover_matches.txt).  Every Z2 symmetry that one can see in the quiver
is tried (exchange of equal parts, reflections of SO(2r) nodes, signs), and H = (H_+ + H_-)/2 is compared with the closure through t^(2K), default 3.  See ../sp3_to_sp5_all_orbits/quotients.py"""
from sp6 import *
import itertools
from math import comb
import quotients as Q
MP=Q.MP; I=Q.I
def closure(name,K):
    D,N=SER[name]; return [sum(N[j]*comb(2*D-1+k-j,k-j) for j in range(min(k,len(N)-1)+1)) for k in range(K+1)]
if __name__=='__main__':
    K=int(sys.argv[1]) if len(sys.argv)>1 else 3; none=[]
    for l in open(os.path.join(HERE,'search','cover_matches.txt')):
        t,a,b,c=[x.strip() for x in l.split('|')]; N,E,sh=nodes(a),edges(b),[tuple(map(int,x)) for x in c.split()]; tested=0; good={}
        goal=closure(t.split('~')[0],K); full=COV[t]['tseries'][:2*K+1:2]; minus=[2*g-f for g,f in zip(goal,full)]
        sm=lambda L,ph: all(sum(p*x[g] for p,x in zip(ph,L))%MP==minus[g]%MP for g in range(len(L[0]))); fp=None
        for d in Q.symmetries(N,E,sh):
            if fp is None:                                                      # the first symmetry is the trivial one: the series of the cover itself
                L=Q.trace(N,E,sh,d,2); fp=[sum(x[g] for x in L)%MP for g in range(3)]==full[:3]
            L=Q.trace(N,E,sh,d,2)
            for ph in itertools.product((1,),(1,MP-1,I,MP-I) if len(sh)==2 and any(L[1]) else (1,)):
                tested+=1; kind='exchange' if 2 in d[1] else 'reflection' if any(d[2]) else 'signs'
                if sm(L,ph) and (kind not in good or sum(d[3])<sum(good[kind][0][3])) and sm(Q.trace(N,E,sh,d,K),ph): good[kind]=(d,ph)
        print('%-26s %-45s %s   cover through t^4: %s, %d symmetries'%(t,a,b,fp,tested),flush=True)
        for kind,((p,k,R,z),ph) in good.items():
            r=[i for i in range(len(N)) if i<=p[i]]; w=[]
            if 2 in k: w.append('exchange of '+' and '.join('%d,%d'%(i,j) for i,j in enumerate(p) if i<j))
            if any(R): w.append('reflection of '+' and '.join(str(r[i]) for i,x in enumerate(R) if x))
            if any(z): w.append('signs of '+' and '.join(str(r[i]) for i,x in enumerate(z) if x))
            if len(sh)==2 and ph[-1]!=1: w.append('phase of the second copy')
            print('     closure through t^%d: %s'%(2*K,', '.join(w)))
        if not good: none.append(t); print('     no quotient gives the closure')
    print(len(none),'quivers without such a quotient:',' '.join(sorted(set(none))))
    # the row of 11 nodes U(1), which has too many nodes U(1) for the searches: its exchange of the two ends gives (2^2,1^8), as in arXiv:2005.05273
    N,E,sh=nodes('u1[1] '+'u1 '*9+'u1[1]'),edges(' '.join('%d-%d'%(i,i+1) for i in range(10))),[(0,)*11]; S=list(Q.symmetries(N,E,sh)); k=6
    ex=next(d for d in S if 2 in d[1] and not any(d[2]) and not any(d[3])); P,M=[[sum(x[g] for x in Q.trace(N,E,sh,d,k))%MP for g in range(k+1)] for d in (S[0],ex)]
    print('row of 11 U(1), divided by the exchange of its ends: closure of (2,2,1^8) through t^%d: %s'%(2*k,all((p+m-2*g)%MP==0 for p,m,g in zip(P,M,closure('sp6_2.2.1.1.1.1.1.1.1.1',k)))))
