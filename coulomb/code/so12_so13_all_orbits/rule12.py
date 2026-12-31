"""The rule of ../so5_to_so11_all_orbits/words.py for (2^2,1^(N-4)) and (3,1^(N-3)) at N = 12 and 13: how many different quivers it gives, that all of them have the
series of the orbit, and which quivers of the list it does not give."""
import paths12,orbits12
from words import words,allsp
from cls import normal,key
from cls2 import Classes2
from ao import run,orb,P
from final import text
from quivers12 import load
def compare():
    """yields n, partition, number of different quivers of the rule, do all have the series of the orbit, number of them that are not in the list, numbers in the list that
    the rule does not give"""
    R={(r['n'],r['lam']):r for r in load()}
    for de in (0,1):
        for n in (12,13):
            lam=((2,2)+(1,)*(n-4)) if de==0 else (3,)+(1,)*(n-3); W=words(n,de); o=tuple(orb(lam)); good=[tuple(sum(x[0][i] for x in v)%P for i in (0,1))==o for v in run([(N,E,sh,(0,)) for _,N,E,sh in W])]
            C=Classes2(); f=lambda N,E,sh:C.find(('x',key(*normal(allsp(N,E),E,sh)))); box=lambda N,sh:'box' if any(s[i] and N[i][2] for s in sh for i in range(len(N))) else None
            L=[(i+1,q) for i,q in enumerate(R[n,lam]['quivers']) if q['kind']=='']
            for N,E,sh in [w[1:] for w in W]+[(q['N'],q['E'],q['sh']) for i,q in L]: C.add('x',allsp(N,E),E,sh,box(N,sh))
            a={f(*w[1:]) for w in W}; b={f(q['N'],q['E'],q['sh']):i for i,q in L}
            yield n,lam,len(a),all(good),len(a-set(b)),sorted(i for k,i in b.items() if k not in a)+[i+1 for i,q in enumerate(R[n,lam]['quivers']) if q['kind']]
if __name__=='__main__':
    R={(r['n'],r['lam']):r for r in load()}
    for n,lam,a,good,miss,more in compare():
        Q=R[n,lam]['quivers']; print('so(%d) %s: %d different quivers from the rule, all equal to the orbit: %s; %d of them not in the list; the list has %d; not from the rule: %s'%(n,lam[:3],a,good,miss,len(Q),[(i,text(Q[i-1]['N'],Q[i-1]['E'],Q[i-1]['sh'])) for i in more]))
