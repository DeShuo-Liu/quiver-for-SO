"""The closed formulas in the proofs of moves 1 and 2, against the sums over the flux (series in q=t^2 through q^40).          python3 check_proofs.py"""
from fractions import Fraction as Fr
import itertools
N=40
def over(p,ks):
    for k in ks:
        for i in range(k,N+1): p[i]+=p[i-k]
    return p
def closed(base,terms):
    """sum of c q^(base+e) / prod(1-q^k), divided by q^base"""
    out=[0]*(N+1)
    for c,e,ks in terms:
        p=[0]*(N+1); e=Fr(e); assert e.denominator==1 and e>=0
        if e<=N: p[int(e)]=c
        out=[x+y for x,y in zip(out,over(p,ks))]
    return out
def summed(base,pairs):
    """sum over the fluxes: pairs (exponent, denominators)"""
    acc={}
    for e,ks in pairs:
        e=Fr(e-base); assert e.denominator==1 and e>=0,e
        if e<=N: acc.setdefault(ks,[0]*(N+1))[int(e)]+=1
    out=[0]*(N+1)
    for ks,p in acc.items(): out=[x+y for x,y in zip(out,over(p,ks))]
    return out
def sp1(base,n):
    M=abs(Fr(n[0]))%1; top=sum(map(abs,n))+N+3; L=[]
    while M<=top: L.append((sum(max(M,abs(x)) for x in n)-2*M,(1,) if M else (2,))); M+=1
    return summed(base,L)
def u1(base,l):
    top=int(max(map(abs,l)))+N+3; c=Fr(l[0])%1; return summed(base,[(sum(abs(c+j-x) for x in l)/2,(1,)) for j in range(-top,top+1)])
if __name__=='__main__':
    h=Fr(1,2); ok1=ok2=True; c1=c2=0
    for p in (0,h):
        for a in itertools.combinations_with_replacement(range(6),3):
            n3,n2,n1=[x+p for x in a]; f=closed(n1,[(n1-n2+1,0,(1,)),(2,1,(1,1)),(-1,n2-n3+1,(1,2)),(-1,n2+n3+1,(1,2))]); c1+=1
            ok1&=sp1(n1,[n1,n2,n3])==f==u1(n1,[h*(n1+n2+n3),h*(n1-n2-n3),h*(-n1+n2-n3),h*(-n1-n2+n3)])
        for a in itertools.combinations_with_replacement(range(5),4):
            for s in (1,-1):
                n4,n3,n2,n1=[x+p for x in a]; n4*=s; f=closed(n1+n2,[(n2-n3+1,0,(1,)),(2,1,(1,1))]+[(-1,b+1,(1,2)) for b in (n1-n2,n3-n4,n3+n4)]); c2+=1
                ok2&=sp1(n1+n2,[n1,n2,n3,n4])==f==sp1(n1+n2,[h*(n1+n2+n3+n4),h*(n1+n2-n3-n4),h*(n1-n2+n3-n4),h*(n1-n2-n3+n4)])
    print('move 1: both sides equal the closed formula for %d backgrounds: %s'%(c1,ok1)); print('move 2: both sides equal the closed formula for %d backgrounds: %s'%(c2,ok2))
