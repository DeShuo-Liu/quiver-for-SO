"""Compare the closed forms N(x) of closed.py with the Hilbert series of so(9) orbits in table 18 of arXiv:1707.06941
(numerators as read from the text of the PDF).  There H = p(x)/((1-x)^(2D) (1+x)^(-a) (1+x^2)^(-b)), so N = p (1+x)^a (1+x^2)^b."""
from closed import num
from jm import dimorb,hseries
PUBLISHED={   # orbit: (first half of p, a, b)
 (7,1,1):([1,5,15,35,60,85,104,110],1,0), (5,3,1):([1,6,22,62,138,227,264],2,0), (5,1,1,1,1):([1,10,55,136,190],2,1),
 (3,3,3):([1,10,56,194,438,578],2,0), (3,3,1,1,1):([1,13,91,335,737,946],1,0), (3,2,2,1,1):([1,14,106,454,788],2,0),
 (3,1,1,1,1,1,1):([1,21,105,175],1,0)}
def mul(p,q):
    r=[0]*(len(p)+len(q)-1)
    for i,x in enumerate(p):
        for j,y in enumerate(q): r[i+j]+=x*y
    return r
def N(lam):
    D=dimorb('so',lam)//2; return num(list(hseries('so',lam,D)),D)
for lam,(half,a,b) in PUBLISHED.items():
    p=half+half[-2::-1]                                               # palindromic of even degree
    for factor in [[1,1]]*a+[[1,0,1]]*b: p=mul(p,factor)
    print(lam,'equal' if p==N(lam) else 'DIFFERENT',N(lam))
p=[1]
for k in (2,4,6,8): p=mul(p,[1]*k)                                    # (9): prod (1-x^k)/(1-x)^36
print((9,),'equal' if p==N((9,)) else 'DIFFERENT',N((9,)))
