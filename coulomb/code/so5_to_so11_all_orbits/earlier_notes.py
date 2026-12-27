"""Every quiver of the published so(7), so(8), so(9) notes: is it in the new list, up to rewritings?"""
import sys,importlib.util,os
import paths
from cls import normal,key; from cls2 import Classes2; from words import allsp; from final import text
from quivers import load as quivers
R=quivers(); base=paths.CODE+'/'
def load(folder,name):
    d=base+folder; sys.path.insert(0,d); s=importlib.util.spec_from_file_location(name+'_x',d+'/'+name+'.py'); m=importlib.util.module_from_spec(s); s.loader.exec_module(m); sys.path.pop(0); return m
C=Classes2(); own={}
def add(T,N,E,sh,box):
    N=[tuple(x) for x in N]; E=[tuple(e) for e in E]; sh=[tuple(s) for s in sh]; N=allsp(N,E); C.add(T,N,E,sh,box); return N,E,sh
for r in R:
    src=next(x for x in R if [x['n'],list(x['lam'])]==r['same_as']) if r['same_as'] else r
    for i,q in enumerate(src['quivers']):
        if q['kind'] in ('loop','third'): continue
        T='so%d_%s'%(r['n'],'.'.join(map(str,r['lam']))); own.setdefault(T,[]).append((i,)+add(T,q['N'],q['E'],q['sh'],q['box']))
new=[]
for tag,m in ((7,load('so7_all_orbits','so7_all')),(8,load('so8_all_orbits','so8_all')),(9,load('so9_all_orbits','so9_all'))):
    for k in ('TABLE','MORE'):
        if not hasattr(m,k): continue
        for row in getattr(m,k):
            if tag==9: lam,name,q,e,opt=row[0],'',row[1],[(i,i+1,s) for i,s in enumerate(row[2] or '-'*(len(row[1])-1))],row[3]
            else: lam,name,q,e,opt=row
            T='so%d_%s'%(tag,'.'.join(map(str,lam)))
            try: new.append((T,k,name,opt)+add(T,q,e,opt.get('shifts',[(0,)*len(q)]),'box' if any(s[i] and q[i][2] for s in opt.get('shifts',[]) for i in range(len(q))) else None))
            except Exception as ex: print('could not read',T,q,e,opt,repr(ex)[:80])
f=lambda T,N,E,sh:C.find((T,key(*normal(N,E,sh)))); cls={}
for T,L in own.items():
    for i,N,E,sh in L: cls.setdefault((T,f(T,N,E,sh)),[]).append(i)
print('two entries of the new list in one class:',[v for v in cls.values() if len(v)>1])
hit={}
for T,k,name,opt,N,E,sh in new:
    c=cls.get((T,f(T,N,E,sh))); hit.setdefault((T,tuple(c) if c else None),[]).append(text(N,E,sh)+(' '+str({x:y for x,y in opt.items() if x!='shifts'}) if opt.keys()-{'shifts'} else ''))
for (T,c),v in sorted(hit.items(),key=str):
    if c is None or len(v)>1: print(T,'new list no.',None if c is None else c[0]+1,v)
print('--- so(9): in the earlier note')
c9={}
for (T,c),v in hit.items():
    if T.startswith('so9') and c is not None: c9.setdefault(T,set()).add(c[0]+1)
print(sum(map(len,c9.values())),{k:sorted(v) for k,v in c9.items()})
