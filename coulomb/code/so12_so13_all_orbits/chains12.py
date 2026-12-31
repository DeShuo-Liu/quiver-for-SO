"""The chain of SO and Sp nodes for every nilpotent orbit of so(12) and so(13).
It is the chain of ../nonspecial_orbits/rule.py, written with connected groups wherever that is possible, by rewritings that do not change the monopole formula:
  Sp(r) with box g+2 -> SO(2r+1) with box g, if each neighbour gives up one half-hyper (done at every second position, so that SO and Sp nodes alternate if they can);
  a single O(2r) node with box f -> Sp(r) with box f+4, and then as above.
A string of two or more O(2r) nodes keeps one common reflection.
  python3 chains12.py      writes the 61 chains and compares each of them with the series of the orbit to all orders in t"""
import sys
import paths12
from orbits12 import orbits
from rule import predicted
from jm import dimorb,special
def connected(p):
    """nodes (T,r,box) and strings of O nodes with a common reflection"""
    ns,nd,fl=predicted(p); one={s[0] for s in fl if len(s)==1}; strings=[s for s in fl if len(s)>1]
    nd=[('c',x[1],x[2]+4) if i in one else tuple(x) for i,x in enumerate(nd)]; N=[list(x) for x in nd]
    for i,n in enumerate(ns):
        if nd[i][0]=='c' and nd[i][2]>=2 and n%2==0:
            nb=[j for j in (i-1,i+1) if 0<=j<len(N)]
            if all(N[j][0]=='c' and N[j][2]>=1 for j in nb):
                N[i]=['b',N[i][1],nd[i][2]-2]
                for j in nb: N[j][2]-=1
    assert sum(x[1] for x in N)==dimorb('so',p)//2
    return [tuple(x) for x in N],strings
def show(N,strings=()):
    r={i for s in strings for i in s}
    return ' '.join(('Sp%d'%k if T=='c' else ('O' if i in r else 'SO')+str(2*k+(T=='b')))+('[%d]'%f if f else '') for i,(T,k,f) in enumerate(N))
def chain(p):
    """text form; for the minimal orbit of so(odd) the part Sp(1) - Sp(1)[2] - SO(2) is written with double edges, as in ../so5_to_so11_all_orbits/chains.py"""
    s=show(*connected(p))
    if p[:3]==(2,2,1) and sum(p)%2 and sum(p)>5: assert s.endswith('Sp1[2] SO2'); s=s[:-10]+'< Sp1/ > SO2'
    return s
if __name__=='__main__':
    from chains import RAW,parse
    from ao import run,orb,P
    same=sum(chain(l)==s for n in RAW for l,s in RAW[n].items()); print('so(5) to so(11): %d of %d chains equal to the table of chains.py'%(same,sum(len(x) for x in RAW.values())))
    J=[]; K=[]
    for n in (12,13):
        for l in orbits(n):
            N,E,sh,O=parse(chain(l)); m=(0,sum(1<<i for i in O)) if O else (0,); K.append((n,l)); J.append((N,E,sh,m))
    bad=0
    for (n,l),j,r in zip(K,J,run(J)):
        nm=len(j[3]); v=tuple(sum(x[m][i] for x in r for m in range(nm))*pow(nm,P-2,P)%P for i in (0,1)); z=v==orb(l); bad+=not z
        print('so(%d) %-28s D=%2d %s %-75s %s'%(n,','.join(map(str,l)),dimorb('so',l)//2,' ' if special('so',l) else '*',chain(l),'equal' if z else 'DIFFERENT'))
    print(len(K),'chains,',bad,'different')
