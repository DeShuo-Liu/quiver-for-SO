"""(3,2^2,1^m) of so(N), N=9,11,13:  trace of the common reflection of the O nodes of the chain of rule 1   =   trace of the exchange of the two equal legs U(2) of rule 2.
Both are evaluated at random points t of the field (exact in t, no cutoff).  Together with the quivers of (2^4,1^m') of so(N+1), which are equal by the moves, this gives rule 1 = rule 2 for (3,2^2,1^m).     python3 check_exchange.py"""
import random
from multiprocessing import Pool
import levelsum
from levelsum import *
row=lambda k: [(i,i+1,'-') for i in range(k-1)]
S2,S1,S4,S5=('d',1,0,0),('c',1,0,0),('d',2,0,0),('b',2,0,0); C=lambda f: ('c',2,f,0); U=lambda r,f=0: ('u',r,f,0); END=[('r',1,0,0),('c',1,4,0)]        # O(4) with the reflection and Sp(1); O(2) gives 1/(1+t^2)
CH={9:[S2,S1,S4,C(4)]+END, 11:[S2,S1,S4,C(1),S5,C(3)]+END, 13:[S2,S1,S4,C(1),S5,C(0),S5,C(3)]+END}
R2={9:[U(1),U(2),U(3),('w',2,1,0)], 11:[U(1),U(2),U(3),U(4,1),('w',2,0,0)], 13:[U(1),U(2),U(3),U(4,1),U(4),('w',2,0,0)]}
# without the trace: the quivers of (2^4,1^(N-7)) of so(N+1)
CH1={9:[S2,S1,S4,C(2),S4,S1,S2], 11:[S2,S1,S4,C(1),S5,C(1),S4,S1,S2], 13:[S2,S1,S4,C(1),S5,C(0),S5,C(1),S4,S1,S2]}
def val(N,E,t): return total(N,E,[[0]*len(N)],lambda z,s:(),t,[])
def job(a):
    n,seed=a; levelsum.ROOT[0]=random.Random(seed).randrange(2,P); t=pow(levelsum.ROOT[0],12,P); A=CH[n]; B=R2[n]; return n,val(A,row(len(A)),t)*inv(1+t*t)%P==val(B,row(len(B)),t)
def full(n):
    levelsum.ROOT[0]=random.Random(4).randrange(2,P); t=pow(levelsum.ROOT[0],12,P); A=CH1[n]; B=R2[n][:-1]; f=R2[n][-1][2]; B=B+[U(2,f),U(2,f)]; k=len(B); E=row(k-1)+[(k-3,k-1,'-')]; return n,val(A,row(len(A)),t)==val(B,E,t)
if __name__=='__main__':
    with Pool() as p:
        for n,ok in p.map(job,[(n,s) for n in CH for s in (1,2)]): print('so(%d) (3,2^2,1^%d): traces equal: %s'%(n,n-7,ok))
        for n,ok in p.map(full,[9,11]): print('so(%d) (2^4,1^%d): chain and unitary quiver equal: %s'%(n+1,n-7,ok))
