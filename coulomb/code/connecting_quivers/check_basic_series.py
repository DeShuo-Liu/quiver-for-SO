"""The basic moves as power series in t, for a box of background fluxes.  Independent of levelsum.py: the sum over the one flux is done directly.          python3 check_basic_series.py"""
from fractions import Fraction as Fr
import itertools
R=40; h=Fr(1,2); ZERO=[int(i%4==0) for i in range(R+1)]; FLUX=[int(i%2==0) for i in range(R+1)]       # 1/(1-t^4), 1/(1-t^2)
def put(S,e,p):
    e=Fr(e); assert e.denominator==1; e=int(e)
    for i in range(max(0,R+1-e)): S[i+e]+=p[i]
def sp1(fl,cls):
    """Sp(1): flavours (k,a) give |kM+a|+|kM-a|; M >= 0, M = cls mod 1"""
    S=[0]*(R+1); M=Fr(cls)%1; top=sum(abs(a) for k,a in fl)+2*R
    while M<=top: put(S,sum(abs(k*M+a)+abs(k*M-a) for k,a in fl)-4*M,FLUX if M else ZERO); M+=1
    return S
def u1(fl,cls):
    """U(1): flavours (k,a) give |ke-a|; e = cls mod 1"""
    S=[0]*(R+1); top=int(sum(abs(a) for k,a in fl))+2*R
    for j in range(-top,top+1): put(S,sum(abs(k*(j+Fr(cls))-a) for k,a in fl),FLUX)
    return S
one=lambda *n: [(1,x) for x in n]
def report(name,pairs): L=[a==b for a,b in pairs]; print('move %-4s %5d backgrounds, through t^%d: %s'%(name,len(L),R,all(L)))
if __name__=='__main__':
    report('1',((sp1(one(a,b,c),a),u1(one(h*(a+b+c),h*(a-b-c),h*(-a+b-c),h*(-a-b+c)),h*(a+b+c))) for p in (0,h) for a,b,c in itertools.product([x+p for x in range(-3,4)],repeat=3)))
    report("1'",((sp1([(2,a),(1,Fr(n,2))],Fr(n,2)),u1([(1,h*a),(1,-h*a),(2,n)],h*a)) for a in range(8) for n in range(10)))
    report("1''",((sp1([(3,Fr(3*l-m,2))],Fr(3*l-m,2)),u1([(1,l),(3,m)],0)) for l in range(-3,4) for m in range(20)))
    report('2',((sp1(one(a,b,c,d),a),sp1(one(h*(a+b+c+s*d),h*(a+b-c-s*d),h*(a-b+c-s*d),h*(a-b-c+s*d)),h*(a+b+c+s*d))) for p in (0,h) for a,b,c,d in itertools.product(*[[x+p for x in range(l,3)] for l in (0,-2,-2,-2)]) for s in (1,-1)))
    report("2'",((sp1([(2,a)]+one(b,c),b),sp1([(2,x)]+one(h*(y+a),h*(y-a)),h*(y+a))) for p in (0,h) for a in range(5) for b,c in itertools.product([x+p for x in range(4)],[x+p for x in range(-3,4)]) for x,y in ((b+c,b-c),(b-c,b+c))))
    report("2''",((sp1([(3,a),(1,n)],a),sp1([(3,h*(a-3*s*n)),(1,h*(a+s*n))],h*(a+s*n))) for p in (0,h) for a in [x+p for x in range(10)] for n in [x+p for x in range(-5,6)] for s in (1,-1)))
