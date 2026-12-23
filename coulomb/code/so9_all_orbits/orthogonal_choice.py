"""SO(2r) or O(2r)?  (1) the four special orbits whose quiver can also end in O(2r);  (2) all choices for (3,2,2,1,1).
O(2r) = average over the identity and the reflection of the node; a common reflection of two nodes gives S(O x O).
Usage: python3 orthogonal_choice.py 6   (through t^12)"""
import sys
from collections import Counter
from so9_all import T,b,c,d,hseries,o,sector,show
K=int(sys.argv[1])
def with_reflection(nodes,at=()):
    """monopole sum with the reflections of the SO(2r) nodes at the given positions inserted together"""
    n=len(nodes); H=sector(nodes,o(nodes),(0,)*n,K,[K]*n,tuple(at)); return [H.get(4*k,0) for k in range(K+1)]
def average(*L):
    assert all(sum(x)%len(L)==0 for x in zip(*L)); return [sum(x)//len(L) for x in zip(*L)]
def orbit(p): return list(hseries('so',p,K))
print('(1) last node SO(2r) or O(2r)')
for lam,nodes in {(7,1,1):T+[c(2),d(3),c(3,2),d(3,4)],(5,3,1):T+[c(2),d(3),c(3,4),d(2)],
                  (5,1,1,1,1):T+[c(2,1),b(2),c(2,1),d(2,2)],(3,1,1,1,1,1,1):[d(1),c(1,1),b(1),c(1),b(1),c(1,1),d(1)]}.items():
    so=with_reflection(nodes); full=average(so,with_reflection(nodes,(len(nodes)-1,)))
    print(lam,show(nodes,o(nodes)),'\n   SO:',so,'\n   O at the end:',full,'= orbit' if full==orbit(lam) else 'NOT the orbit')
print('(2) (3,2,2,1,1):  SO(2)-Sp(1)-SO(4)-Sp(2)[2]-X-Sp(1)-Y')
q=T+[c(2,2),d(2),c(1),d(1)]; e,x,y,xy=(with_reflection(q,at) for at in ((),(4,),(6,),(4,6))); lam=(3,2,2,1,1)
for name,h in (('SO(4), SO(2)',e),('O(4), SO(2)',average(e,x)),('SO(4), O(2)',average(e,y)),('O(4) x O(2)',average(e,x,y,xy)),('S(O(4)xO(2))',average(e,xy))):
    print('   %-13s'%name,h,'= orbit' if h==orbit(lam) else '= (2^4,1^2) of so(10)' if h==orbit((2,2,2,2,1,1)) else '')
