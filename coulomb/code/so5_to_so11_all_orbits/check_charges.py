"""Symmetry check of all quivers.  The topological charges of the U(r) and SO(2) nodes at t^2 must be the roots of so(N) (of so(8) for (3,2,2) of so(7)
and of so(12) for (3,2,2,2,2) of so(11)), restricted to a subtorus, and the series with these charges must be the character of the orbit closure (refine.py).
  python3 check_charges.py [processes] [seconds]     every class of classes.json, the chains, and the two quivers with a closed loop
Results are collected in charges.txt; quivers that are already there are not repeated.  Delete the file to start again."""
import sys,time,os,random
from multiprocessing import Pool
from collections import Counter
import paths
from chains import RAW,parse
from final import load
from refine import refined,embed,orbit_series,pwv,MP
from quivers import snodes,sedges,scopies,load as quivers
import loopcharge
import so7_refined as Z                                                      # ../so7_all_orbits: direct sum over the whole Weyl group, for the common reflection
Z.inv=lambda x:pow(x,MP-2,MP)
H=os.path.dirname(os.path.abspath(__file__)); FILE=H+'/charges.txt'; LARGER={'so7_3.2.2':(2,2,2,2),'so11_3.2.2.2.2':(2,)*6}
def lam(t): return LARGER.get(t) or tuple(int(x) for x in t.split('_')[1].split('.'))
def reflected(l,N,E,sh,O,K):
    ch,cur=Z.currents(N,E,sh,O); rng=random.Random(3); w=[rng.randrange(2,MP-1) for _ in ch]; fug={i:(lambda x,z=z:pwv(z,x)) for i,z in zip(ch,w)}; left=[int(x) for x in Z.monopole(N,E,sh,O,K,fug,MP)]
    return 'ok' if any(orbit_series(l,im,w,K,rng)==left for im in embed(sum(l),cur)) else 'charges differ'
def job(a):
    kind,t,N,E,sh,O,K=a; s=time.time()
    if kind=='reflection': r=reflected(lam(t),N,E,sh,O,K)
    elif kind=='loop': r=loopcharge.check(lam(t),N,E,sh,K)[0]
    else: r=refined(lam(t),N,E,sh,K)[0]
    return a,r,time.time()-s
def label(a): kind,t,N,E,sh,O,K=a; return ' | '.join((kind,t,snodes(N),sedges(E),scopies(sh)))
if __name__=='__main__':
    P=int(sys.argv[1]) if len(sys.argv)>1 else 4; limit=float(sys.argv[2]) if len(sys.argv)>2 else 1e9; t0=time.time()
    J=[('tree',t,N,E,sh,(),4) for t,N,E,sh,box,al in load()]
    for n in RAW:
        for l in RAW[n]: N,E,sh,O=parse(RAW[n][l]); J.append(('reflection' if O else 'chain','so%d_%s'%(n,'.'.join(map(str,l))),N,E,sh,O,3 if O or n>=10 else 4))
    J+=[('loop',r['target'],q['N'],q['E'],q['sh'],(),5 if r['n']==6 else 3) for r in quivers() for q in r['quivers'] if q['kind']=='loop']
    done={l.rsplit(' | ',1)[0] for l in open(FILE)} if os.path.exists(FILE) else set(); J=[j for j in J if label(j) not in done]; print(len(done),'done,',len(J),'to do',flush=True)
    J.sort(key=lambda j:(j[0]=='tree',-sum(x[1] for x in j[2])))
    with Pool(P) as p, open(FILE,'a') as f:
        for a,r,t in p.imap_unordered(job,J):
            print(label(a)+' | '+r+', through t^%d'%(2*a[-1]),file=f,flush=True)
            if time.time()-t0>limit: print('time limit, run again for the rest'); p.terminate(); break
    L=sorted(open(FILE)); open(FILE,'w').write(''.join(L)); L=[l.rstrip('\n').split(' | ') for l in L]; print(len(L),'quivers:',dict(Counter((l[0],l[-1].split(' (')[0].split(', through')[0]) for l in L)))
