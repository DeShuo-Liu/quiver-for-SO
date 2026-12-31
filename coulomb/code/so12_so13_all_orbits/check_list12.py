"""Is quivers.json exactly what the search and the rule gave?  Every class of classes.json with the right charges (charges.txt) must be one quiver of the list, up to the
rewritings of cls.py and cls2.py, and no quiver may be listed twice."""
import paths12,orbits12
from cls import normal,key
from cls2 import Classes2
from final12 import load as classes
from quivers12 import load
from quivers import snodes,sedges,scopies
from words import allsp
import charges12
def run():
    ok={k:r.startswith('ok') for k,r in charges12.read().items()}; lam=lambda t:tuple(int(x) for x in t.split('_')[1].split('.'))
    C=Classes2(); found={}; own={}; other=[]; wrong=[]; bad=[]
    def add(t,N,E,sh,box): N=allsp(N,E); C.add(t,N,E,sh,box); return t,key(*normal(N,E,sh))
    CL=classes()
    for t,N,E,sh,box,al in CL:
        k=add(t,N,E,sh,box); v=(t,snodes(N),sedges(E),scopies(sh))
        if ok[charges12.same('tree',lam(t),N,E,sh)]: found[k]=v
        else: wrong.append(v)
    for r in load():
        t='so%d_%s'%(r['n'],'.'.join(map(str,r['lam'])))
        for i,q in enumerate(r['quivers']):
            if not ok[charges12.same({'refl':'reflection'}.get(q['kind'],q['kind']) or 'tree',r['lam'],q['N'],q['E'],q['sh'])]: bad.append((r['n'],r['lam'],i+1))
            if q['kind']=='': own.setdefault(add(t,q['N'],q['E'],q['sh'],q['box']),[]).append((r['n'],r['lam'],i+1))
            else: other.append((r['n'],r['lam'],i+1,q['kind']))
    A={}; B={}
    for k,v in found.items(): A.setdefault(C.find(k),[]).append(v)
    for k,v in own.items(): B.setdefault(C.find(k),[]).extend(v)
    return dict(classes=len(CL),wrong=wrong,bad=bad,one=[v for v in A.values() if len(v)>1],twice=[v for v in B.values() if len(v)>1],missing=[A[k] for k in A if k not in B],
                extra=sorted(v for k in B if k not in A for v in B[k]),other=other,total=len(B)+len(other))
if __name__=='__main__':
    X=run(); L=X['extra']
    print(X['classes'],'classes found by the search,',len(X['wrong']),'with the wrong charges',X['wrong']); print('wrong charges in the list:',X['bad'])
    print('two classes that are one quiver:',X['one']); print('listed twice:',X['twice']); print('found, but not in the list:',X['missing'])
    print('in the list, but not found by the search:',len([v for v in L if v[2]==1]),'chains and',len([v for v in L if v[2]>1]),'others:',[v for v in L if v[2]>1])
    print('not trees of the search:',X['other']); print('different quivers:',X['total'])
