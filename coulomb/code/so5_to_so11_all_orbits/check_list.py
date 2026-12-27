"""Is quivers.json exactly what the search found?  Every class of classes.json with the right charges (charges.txt) must be one tree quiver of the list, up to the rewritings
of cls.py and cls2.py, and every tree quiver of the list must be such a class or the chain of the orbit."""
import paths
from cls import normal,key
from cls2 import Classes2
from final import load as classes
from quivers import load,snodes,sedges,scopies
from words import allsp
ok={}
for l in open(paths.HERE+'/charges.txt'):
    w=l.rstrip('\n').split(' | ')
    if w[0]=='tree': ok[tuple(w[1:5])]=w[5].startswith('ok')
C=Classes2(); found={}; own={}
def add(t,N,E,sh,box):
    N=allsp(N,E); C.add(t,N,E,sh,box); return t,key(*normal(N,E,sh))
for t,N,E,sh,box,al in classes():
    k=add(t,N,E,sh,box)
    if ok[t,snodes(N),sedges(E),scopies(sh)]: found[k]=(t,snodes(N),sedges(E),scopies(sh))
wrong=sum(not v for v in ok.values())
for r in load():
    for i,q in enumerate(r['quivers']):
        if q['kind']=='': own.setdefault(add(r['target'],q['N'],q['E'],q['sh'],q['box']),[]).append((r['n'],r['lam'],i+1))
A={}; B={}
for k,v in found.items(): A.setdefault(C.find(k),[]).append(v)
for k,v in own.items(): B.setdefault(C.find(k),[]).extend(v)
print(len(ok),'classes found by the search,',wrong,'with the wrong charges')
print('two classes that are one quiver:',[v for v in A.values() if len(v)>1])
print('found, but not in the list:',[A[k] for k in A if k not in B])
print('in the list, but not found (chains beyond the ranks of the search):',[B[k] for k in B if k not in A])
twice=[v for v in B.values() if len(v)>1]; assert all(len({x[:2] for x in v})==len(v) for v in twice); print('in the list for two orbits:',len(twice),'of',sorted({x[:2] for v in twice for x in v}))
other=[(r['n'],r['lam'],i+1,q['kind']) for r in load() for i,q in enumerate(r['quivers']) if q['kind']]
print('not trees of this search:',other); print('different quivers:',len(B)+len(other))
