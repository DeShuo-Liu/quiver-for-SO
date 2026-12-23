"""The forms with O(2r) nodes, and what SO(2r) gives instead: exact comparison."""
from exact import *
d=lambda r,f=0:('d',r,f); c=lambda r,f=0:('c',r,f); b=lambda r,f=0:('b',r,f)
T=[d(1),c(1),d(2)]
for lam,q in [((7,1,1),T+[c(2),d(3),c(3,2),d(3,4)]),((5,3,1),T+[c(2),d(3),c(3,4),d(2)]),((5,1,1,1,1),T+[c(2,1),b(2),c(2,1),d(2,2)]),((3,1,1,1,1,1,1),[d(1),c(1,1),b(1),c(1),b(1),c(1,1),d(1)])]:
    D,n=orbit(lam); a,x=solve(q,o(q),(0,)*len(q)); M=2*(-(-a//x))+2*D; h=hilb(q,o(q),None,(len(q)-1,),M); num=numerator(h,D,M); print(lam,show(q,o(q)),'with O at the end:','EQUAL to all orders' if num[:D+1]==n and not any(num[D+1:]) else 'DIFFERS',flush=True)
