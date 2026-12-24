"""Group the hits of the search: two quivers are the same here if their monopole formulas agree term by term.
Rules: U(1)=SO(2); a node whose only edges are long ends can be rescaled (rank one, no vector multiplet or Sp(1)); SO(2r+1)[f] = Sp(r)[f+2] with the zero weight moved to the neighbours' boxes."""
import re,sys
from collections import defaultdict
from fractions import Fraction as F
def parse(line):
    m=re.match(r'HIT t(\d+) (\S+) : (.*?) \|(.*?) ; lattice(.*)$',line.strip()); o,name,nod,edg,lat=m.groups()
    N=[]
    for w in nod.split():
        a=re.match(r'([dbcua])(\d+)(?:\[(\d+)\])?$',w); N.append((a[1],int(a[2]),int(a[3] or 0)))
    E=[]
    for w in edg.split():
        a=re.match(r'(\d+)(-|>>|<<|>|<|=)(\d+)$',w); E.append((int(a[1]),a[2],int(a[3])))
    return int(o),name,N,E,lat.strip()
S={'-':(1,1,1),'>':(2,1,1),'<':(1,2,1),'=':(1,1,2),'>>':(3,1,1),'<<':(1,3,1)}
def canon(N,E,lat):
    n=len(N); k=[]; ty=[]
    for T,r,f in N:
        ty.append({'d':'D','b':'C','c':'C','u':'U','a':'A'}[T] if not (T in 'du' and r==1) else 'T')     # T: SO(2)=U(1)
        k.append(F({'d':f,'b':f-2,'c':f-4,'u':f,'a':f}[T]))
    ed=[]
    for i,s,j in E:
        a,b,m=S[s]; ed.append([i,j,a,b,m])
        if N[i][0]=='b': k[j]+=b*m
        if N[j][0]=='b': k[i]+=a*m
    # half-odd allowed on which nodes?  read the lattice only as a label
    # rescale rank-one nodes all of whose edges are long, if the lattice contains their half-odd copy
    deg=defaultdict(list)
    for e in ed: deg[e[0]].append((e,2)); deg[e[1]].append((e,3))
    res=[1]*n
    full=lat.count(',')+1 if lat else 1
    for i in range(n):
        if N[i][1]==1 and deg[i] and all(e[p]==2 for e,p in deg[i]):
            if ty[i]=='T' or ty[i]=='C':
                for e,p in deg[i]: e[p]=1
                k[i]=k[i]/2; res[i]=2
                if ty[i]=='C': pass
    # canonical string of the tree: minimum over roots
    nb=defaultdict(list)
    for i,j,a,b,m in ed: nb[i].append((j,a,b,m)); nb[j].append((i,b,a,m))
    def st(i,p):
        return '%s%d(%s)'%(ty[i],N[i][1],k[i])+'{'+','.join(sorted('%d:%d*%d'%(a,b,m)+st(j,i) for j,a,b,m in nb[i] if j!=p))+'}'
    return min(st(i,-1) for i in range(n)),res
def score(N,E):
    same=sum((N[i][0] in 'db')==(N[j][0] in 'db') and not {'u','a'}&{N[i][0],N[j][0]} and not (N[i][:2]==('d',1) or N[j][:2]==('d',1)) for i,s,j in E)
    return (same,sum(s in('>','<','>>','<<') for _,s,_ in E),sum(s=='=' for _,s,_ in E),len(N))
if __name__=='__main__':
    G=defaultdict(list)
    for f in sys.argv[1:]:
        for l in open(f):
            if l.startswith('HIT'):
                o,name,N,E,lat=parse(l); c,res=canon(N,E,lat); G[name,c].append((score(N,E),o,l.strip(),lat))
    for (name,c),L in sorted(G.items(),key=lambda z:(z[0][0],min(z[1]))):
        L.sort(); print('%s  %d forms, best: %s'%(name,len(L),L[0][2][4:]))
    print(len(G),'classes')
