"""Every hit of the tree search for the orbits of so(8), tested without a cutoff on the fluxes.  Hits are grouped by equal monopole formula (canon.py) and lattice;
one member of each group is compared with the orbit, first through t^16 and then to all orders in t.  Also: is every summed copy allowed (all charges of the matter,
boxes included, integers), and is it the full allowed lattice?       usage: forms.py hits.txt"""
import sys,os; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
from canon import parse,canon
from so8_all import *
from collections import defaultdict
from multiprocessing import Pool
AB={'-':(1,1),'=':(1,1),'>':(2,1),'<':(1,2),'>>':(3,1),'<<':(1,3)}
def comps(n,E):
    c=list(range(n))
    def f(x):
        while c[x]!=x: x=c[x]
        return x
    for i,s,j in E:
        if s in '-=': c[f(j)]=f(i)
    seen=[]
    for i in range(n):
        if f(i) not in seen: seen.append(f(i))
    return [seen.index(f(i)) for i in range(n)],len(seen)
def allowed(N,E,sh):
    if any(s and f for s,(T,r,f) in zip(sh,N)): return False
    for i,s,j in E:
        a,b=AB[s]; x,y=sh[i],sh[j]
        if (a*x+b*y)%2 or (N[i][0]=='b' and b*y%2) or (N[j][0]=='b' and a*x%2): return False
    return True
def same(N,E): return sum((N[i][0] in 'db')==(N[j][0] in 'db') and not {'u','a'}&{N[i][0],N[j][0]} and s=='-' and not (N[i][:2]==('d',1) or N[j][:2]==('d',1)) for i,s,j in E)
def job(a):
    name,D=a; best=sorted(D.items(),key=lambda z:z[1][:5]); txt,v=best[0]; N,E,sh=v[6],v[7],v[5]
    lam=tuple(int(x) for x in name.split('_')[1].split('.')); ed=[(i,j,s) for i,s,j in E]; ref=list(hseries('so',lam,8)); ok=None
    try: h=hilb(N,ed,8,sh)
    except AssertionError as x: return name,txt,show(N,ed),len(D),v,None,-1,[str(x)]
    k=next((i for i in range(9) if h[i]!=ref[i]),None)
    if k is None: ok,M,_=check(lam,N,ed,dict(shifts=sh))
    return name,txt,show(N,ed),len(D),v,ok,k,h[:6]
if __name__=='__main__':
    G=defaultdict(dict)
    for f in sys.argv[1:]:
        for l in open(f):
            if not l.startswith('HIT'): continue
            o,name,N,E,lat=parse(l); key,_=canon(N,E,lat); co,m=comps(len(N),E)
            for L in lat.replace('} {','}|{').split('|'):
                S=[int(x) for x in L.strip('{} ').split(',')]; sh=[tuple((v>>co[i])&1 for i in range(len(N))) for v in S]
                al=all(allowed(N,E,s) for s in sh); full=[tuple((v>>co[i])&1 for i in range(len(N))) for v in range(2**m)]; full=[s for s in full if allowed(N,E,s)]
                txt=l.strip().split(' : ')[1].split(' ;')[0]; G[name,key,L][txt]=(not al,sorted(sh)!=sorted(full),same(N,E),sum(s in('>','<','>>','<<') for _,s,_ in E),len(N),sh,N,E,len(full))
    J=sorted(G.items(),key=lambda z:(z[0][0],min(v[:5] for v in z[1].values()))); k=n=0
    with Pool(4) as p:
        for name,txt,sw,nf,v,ok,bad,h in p.imap(job,[(z[0][0],z[1]) for z in J]):
            n+=1
            if ok is None: print('   %-14s %-78s fails %s %s'%(name,sw,'at t^%d'%(2*bad) if bad>=0 else '',h)); continue
            k+=1; sh=v[5]; print('%2d %-14s %-70s %d forms  %s%s same-type edges %d  copies %d of %d %s   %s'%(k,name,sw,nf,'NOT ALLOWED ' if v[0] else '','part of the lattice ' if v[1] else 'full lattice ',v[2],len(sh),v[8],sh if len(sh)>1 else '','EQUAL to all orders' if ok else 'DIFFERS'),flush=True)
    print(n,'groups,',k,'equal to the orbit')
