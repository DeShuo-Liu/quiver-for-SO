"""What the search found.  Reads the HIT lines of logs/*.txt (quivers and sets of copies that agree with an orbit through t^6).

1. Rewriting.  A U(1) node whose edges are all double (triple) at its own end, with a box that allows it, and which is summed over its copies in Z/2 (Z/3), has
   the monopole formula of an ordinary U(1) with ordinary edges: rename 2m (3m) to m.  Such nodes are renamed until none is left.
2. If only integer and half-odd fluxes remain, the quiver belongs to the first search.  For so(7) and so(8) the script looks it up in the lists of that search
   (so7_all_orbits/search/hits.txt, so8_all_orbits/search/hits.txt) and prints the ones that are not there.  Orbits with the same series share one list:
   (3,1^5) and (2^4) of so(8) with (3,2^2) of so(7), and (5,1^3) with (4^2) of so(8).
3. The others need finer fluxes.  They are grouped with canon.py and tested without a cutoff, to all orders in t.
Orbits of so(5) and so(6) are targets of the search only by the way and are left out here.

usage: python3 hits.py > hits.txt"""
import re,sys,os,glob
H=os.path.dirname(os.path.abspath(__file__)); C=os.path.join(H,'..'); sys.path[:0]=[H,os.path.join(C,'so8_all_orbits'),os.path.join(C,'so8_all_orbits','search')]
from fractions import Fraction as F
from collections import defaultdict
from math import comb
from multiprocessing import Pool
from canon import canon,parse as parse1
from so8_all import show
from jm import hseries,dimorb
from copies import Copy,allowed,MU
def parse(l):
    m=re.match(r'HIT t(\d+) (\S+) : (.*?) \|(.*?) ; copies (\d+) of (\d+) ; N=(\d+) (.*)$',l.strip()); N=int(m[7]); V=[]; E=[]
    for w in m[3].split(): a=re.match(r'([dbcua])(\d+)(?:\[(\d+)\])?$',w); V.append([a[1],int(a[2]),int(a[3] or 0)])
    for w in m[4].split(): a=re.match(r'(\d+)(-|>>|<<|>|<|=)(\d+)$',w); E.append([int(a[1]),a[2],int(a[3])])
    S={tuple(F(int(x),N) for x in g.split(',')) for g in re.findall(r'\(([^)]*)\)',m[8])}; assert len(S)==int(m[5]); return m[2],V,E,S
def rename(V,E,S):
    n=len(V); again=True
    while again:
        again=False
        for i,(T,r,f) in enumerate(V):
            mult=[MU[k][0] if a==i else MU[k][1] for a,k,b in E if i in (a,b)]
            for g in (3,2):
                if T=='u' and r==1 and mult and set(mult)=={g} and f%g==0 and tuple(F(int(j==i),g) for j in range(n)) in S:
                    for e in E:
                        if i in (e[0],e[2]): e[1]='-'
                    V[i][2]=f//g; S={tuple((g*x)%1 if j==i else x for j,x in enumerate(s)) for s in S}; again=True; break
    return V,E,S
finest=lambda S: max(x.denominator for s in S for x in s)
def numer(h,D,K): return [sum((-1)**i*comb(2*D,i)*h[k-i] for i in range(min(k,2*D)+1)) for k in range(K+1)]
def exact(a):
    """compare with the orbit first through t^16, then through the degree of a common denominator"""
    name,V,E,S=a; lam=tuple(int(x) for x in name.split('_')[1].strip('*').split('.')); D=dimorb('so',lam)//2; ref=list(hseries('so',lam,max(8,D+3))); ed=[(i,j,k) for i,k,j in E]
    mult=defaultdict(int)
    for x in S: mult[min(x,tuple((-z)%1 for z in x))]+=1                      # charge conjugation: x and -x have the same series
    Q={x:Copy(V,ed,x) for x in mult}; tot=lambda K: [sum(c) for c in zip(*[[m*z for z in Q[x].series(K)] for x,m in mult.items()])]
    h=tot(8)
    if h!=ref[:9]: return a,'fails at t^%d'%(2*next(i for i in range(9) if h[i]!=ref[i]))
    M=sum(m*Q[x].bound() for x,m in mult.items())+2*D
    if M>2000: K=100; n=numer(tot(K),D,K); r=numer(ref,D,D+3); return a,('agrees through t^%d (all orders would need t^%d)' if n[:D+1]==r[:D+1] and not any(n[D+1:]) else 'DIFFERS before t^%d (t^%d)')%(2*K,2*M)
    n=numer(tot(M),D,M); r=numer(ref,D,D+3); assert r[D+1:]==[0,0,0]
    return a,('EQUAL to all orders (compared through t^%d)' if n[:D+1]==r[:D+1] and not any(n[D+1:]) else 'DIFFERS beyond t^16 (compared through t^%d)')%(2*M)
if __name__=='__main__':
    ser={}                                                                    # name of an orbit -> its series, which is the key of all lists
    for f in glob.glob(os.path.join(H,'T_*.txt')):
        for l in open(f): w=l.split(); ser[w[0].strip('*')]=(os.path.basename(f),)+tuple(w[1:])
    first={}
    for f in ('so7','so8'):
        for l in open(os.path.join(C,f+'_all_orbits','search','hits.txt')):
            o,name,N,E,lat=parse1(l); first.setdefault(ser[name.strip('*')],set()).add(canon(N,E,lat)[0])
    G={}; total=old=low=0; miss={}; seen=defaultdict(set)
    for f in sorted(glob.glob(os.path.join(H,'logs','*.txt')),key=lambda f:[int(x) if x.isdigit() else 0 for x in re.split(r'[_.]',os.path.basename(f))]):
        for l in open(f):
            if not l.startswith('HIT'): continue
            name,V,E,S=parse(l)
            if name[:4] in ('so5_','so6_'): low+=1; continue
            total+=1; V,E,S=rename(V,E,S); V=[tuple(v) for v in V]; E=[tuple(e) for e in E]; key=canon(V,E,'')[0]
            if finest(S)<=2:
                old+=1; o=name.strip('*')
                if o[:3] in ('so7','so8'):
                    seen[o].add(key)
                    if key not in first.get(ser[o],()): miss.setdefault((o,key),(V,E,S))
                continue
            G.setdefault((name,key,len(S)),[]).append((name,V,E,S))
    print('%d hits, and %d for so(5) and so(6).  %d of the %d are quivers with integer and half-odd fluxes after renaming U(1) nodes.'%(total,low,old,total))
    print('Of these, for so(7) and so(8): '+'; '.join('%s %d quivers'%(k.replace('_',' ').replace('.',','),len(v)) for k,v in sorted(seen.items())))
    print('Not in the lists of the first search: %s'%('none' if not miss else ''))
    for (o,key),(V,E,S) in miss.items(): print('   %-16s %s   %d copies'%(o,show(V,[(i,j,k) for i,k,j in E]),len(S)))
    print('\n%d quivers need finer fluxes:'%len(G)); J=[min(L,key=lambda a:len(show(a[1],[(i,j,k) for i,k,j in a[2]]))) for L in G.values()]
    with Pool(2) as p:
        for (name,V,E,S),res in p.imap(exact,J):
            ed=[(i,j,k) for i,k,j in E]; box={i:max(s[i].denominator for s in S) for i,(T,r,f) in enumerate(V) if f}; A=allowed(V,ed,box)
            print('   %-16s %-92s %3d of %s copies, 1/%d   %s'%(name.replace('_',' '),show(V,ed),len(S),len(A) if A else 'infinitely many',finest(S),res),flush=True)
