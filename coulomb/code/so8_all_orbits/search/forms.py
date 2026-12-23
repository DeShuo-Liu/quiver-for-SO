"""Every hit of the tree search for the orbits of so(8): which lattice does it sum, is every copy allowed (all charges of the matter, boxes included, integers), is it the full allowed lattice?
Group by equal monopole formula (canon.py), test one representative of each group to all orders in t."""
import sys,itertools; sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..'))
from canon import parse,canon
from so8_all import *
from collections import defaultdict
KD={'-':'-','>':'>','<':'<','=':'='}
def comps(n,E):
    c=list(range(n))
    def f(x):
        while c[x]!=x: x=c[x]
        return x
    for i,s,j in E:
        if s in '-=': c[f(j)]=f(i)
    seen=[]; 
    for i in range(n):
        if f(i) not in seen: seen.append(f(i))
    return [seen.index(f(i)) for i in range(n)],len(seen)
def allowed(N,E,sh):
    if any(s and f for s,(T,r,f) in zip(sh,N)): return False
    for i,s,j in E:
        a,b={'-':(1,1),'=':(1,1),'>':(2,1),'<':(1,2),'>>':(3,1),'<<':(1,3)}[s]; x,y=sh[i],sh[j]
        if (a*x+b*y)%2 or (N[i][0]=='b' and b*y%2) or (N[j][0]=='b' and a*x%2): return False
    return True
def same(N,E): return sum((N[i][0] in 'db')==(N[j][0] in 'db') and 'u' not in (N[i][0],N[j][0]) and s in '-' and not (N[i][:2]==('d',1) or N[j][:2]==('d',1)) for i,s,j in E)
if __name__=='__main__':
    G=defaultdict(dict)
    for f in sys.argv[1:]:
        for l in open(f):
            if not l.startswith('HIT t10'): continue
            o,name,N,E,lat=parse(l); key,_=canon(N,E,lat); co,m=comps(len(N),E)
            for L in lat.replace('} {','}|{').split('|'):
                S=[int(x) for x in L.strip('{} ').split(',')]; sh=[tuple((v>>co[i])&1 for i in range(len(N))) for v in S]
                al=all(allowed(N,E,s) for s in sh); full=[tuple((v>>co[i])&1 for i in range(len(N))) for v in range(2**m)]; full=[s for s in full if allowed(N,E,s)]
                txt=l.strip()[8:].split(' : ')[1].split(' ;')[0]
                G[name,key,len(S)>1 and L or L][txt]=(not al,sorted(sh)!=sorted(full),same(N,E),sum(s in('>','<') for _,s,_ in E),len(N),sh,N,E,len(full))
    k=0
    for (name,key,L),D in sorted(G.items(),key=lambda z:(z[0][0],min(v[:5] for v in z[1].values()))):
        best=sorted(D.items(),key=lambda z:z[1][:5]); txt,v=best[0]; k+=1; N,E,sh=v[6],v[7],v[5]
        lam=tuple(int(x) for x in name[4:].split('.')); ed=[(i,j,s) for i,s,j in E]; ok=None
        if all(s in KD for _,_,s in ed): ok,M,h=check(lam,N,ed,dict(shifts=sh))
        print('%2d %-12s %-62s %d forms  %s%s same-type edges %d  copies %d of %d %s   %s'%(k,name[4:],show(N,ed) if ok is not None else txt,len(D),'NOT ALLOWED ' if v[0] else '','part of the lattice ' if v[1] else 'full lattice ',v[2],len(sh),v[8],sh if len(sh)>1 else '', {True:'EQUAL to all orders',False:'DIFFERS',None:'-'}[ok]),flush=True)
