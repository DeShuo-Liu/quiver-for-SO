"""Two rules for the reflection of an SO(2r) node.
 old  (arXiv:1410.1548, 1707.06941): the reflection acts on fluxes and Casimirs only.
 new  (arXiv:2505.03875, from the index): it also multiplies a monopole operator by (-1)^(sum of the fluxes of each neighbouring Sp node).
The extra sign is the action of an element of SO(9) (minus one on the directions beyond the block), so the two reflections are different Z2 symmetries of the
same SO(2r) quiver.  Checked against the O(4)+ and O(6)+ series printed in Tables 8 and 9 of arXiv:2505.03875."""
import so9_all as S
from so9_all import *
def trace(q,K,refl,signs):
    base=S.node
    def node(T,r,f,s,B,K_,rf=False):
        P,V,C=base(T,r,f,s,B,K_,rf); return P,V,C
    e=o(q); n=len(q); tot=Counter()
    # signs: insert (-1)^(sum m) on the listed nodes by hand in a copy of the chain sum
    orig=S.node
    cur={'i':-1}
    def nd(T,r,f,s,B,K_,rf=False):
        cur['i']+=1; P,V,C=orig(T,r,f,s,B,K_,rf)
        if cur['i'] in signs:
            g=1-2*((abs(P).sum(1)//2)%2); C=C*g[:,None]
        return P,V,C
    S.node=nd
    try: h=S.sector(q,e,(0,)*n,K,[K]*n,refl)
    finally: S.node=orig
    return [h.get(4*i,0) for i in range(K+1)]
def nb(q,refl):
    """Sp neighbours, a node that is next to two reflected nodes drops out"""
    c=Counter(j for i in refl for j in (i-1,i+1) if 0<=j<len(q)); assert all(q[j][0]=='c' for j in c); return tuple(j for j,k in c.items() if k%2)
K=6
Q=[('(5,3,1)  ..Sp(3)[4]-O(4)',T+[c(2),d(3),c(3,4),d(2)],(6,),(5,3,1),[1,22,364,4487,44162,361288,2536912]),
   ('(7,1^2)  ..Sp(3)[2]-O(6)[4]',T+[c(2),d(3),c(3,2),d(3,4)],(6,),(7,1,1),[1,22,357,4319,41404,329062,2243869]),
   ('(5,1^4)  ..Sp(2)[1]-O(4)[2]',T+[c(2,1),b(2),c(2,1),d(2,2)],(6,),(5,1,1,1,1),None),
   ('(3,1^6)  ..Sp(1)[1]-O(2)',[d(1),c(1,1),b(1),c(1),b(1),c(1,1),d(1)],(6,),(3,1,1,1,1,1,1),None),
   ('(3,2^2,1^2)  S(O(4)xO(2))',T+[c(2,2),d(2),c(1),d(1)],(4,6),(3,2,2,1,1),None)]
if __name__=='__main__':
    for name,q,rf,lam,pub in Q:
        so=trace(q,K,(),()); old=trace(q,K,rf,()); new=trace(q,K,rf,nb(q,rf)); h=lambda x:[(a+b_)//2 for a,b_ in zip(so,x)]
        orb=list(hseries('so',lam,K)); print(name); print('   connected group   ',so); print('   old rule          ',h(old),'equal to the orbit' if h(old)==orb else 'DIFFERS from the orbit')
        print('   new rule          ',h(new),'' if pub is None else 'equal to the published O+ series' if h(new)==pub else 'DIFFERS from the published series %s'%pub)
