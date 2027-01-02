"""S1 as a power series in t:  U(3)_a, |3a_i-b_j|, the 3a_i equal mod 3   =   SO(3)_c, Sp(1)_e, SO(2)_w with |c+-2e|+|c+-(e+r)|+|c+-(e-r)|+|w+-e|, r=(b1-b2)/2=rho/2, e=w=r mod 1.          python3 check_S1.py"""
from fractions import Fraction as Fr
from collections import defaultdict
N=40                                                                            # orders t^0 .. t^N
def mulcas(p,d):
    """multiply by 1/(1-t^(2d))"""
    for n in range(2*d,N+1): p[n]+=p[n-2*d]
    return p
def left(rho):
    out=[0]*(N+1); L=N//2+4
    for k in range(3):
        B=defaultdict(lambda:[0]*(N+1)); r=Fr(rho,2)
        # a_i = (r + k)/3 + Z  (all 3a_i equal mod 3)
        A=[Fr(r+k,3)+j for j in range(-L,L+1)]; A=[a for a in A if abs(a)<=N]
        for i,a in enumerate(A):
            for j in range(i,len(A)):
                b=A[j]
                for l in range(j,len(A)):
                    c=A[l]; e=sum(abs(3*x-r)+abs(3*x+r) for x in (a,b,c))-2*(c-a)*2
                    # vector multiplet: -2(|a-b|+|b-c|+|a-c|) = -4(c-a)
                    if e<=N:
                        assert e.denominator==1; m=(1,1,1) if a<b<c else (1,2,3) if a==b==c else (1,1,2); B[m][int(e)]+=1
        for m,p in B.items():
            for d in m: mulcas(p,d)
            out=[x+y for x,y in zip(out,p)]
    return out
def V2(a,b,c): return abs(a+b+c)+abs(a+b-c)+abs(a-b+c)+abs(a-b-c)               # 2 V
def right(rho):
    B=defaultdict(lambda:[0]*(N+1)); M=2*N
    for c in range(0,M):
        for e in range(rho%2,M,2):
            x=V2(c,0,e)+V2(2*c,e,rho)-4*c-4*e
            if x+2*e>2*N: continue
            m=(1 if c else 2,1 if e else 2,1)
            for w2 in range(-2*N-e,2*N+e+1,2):                                     # w = w2/2 = e/2 mod 1
                y=x+abs(w2+e)+abs(w2-e)
                if y<=2*N: assert y%2==0; B[m][y//2]+=1
    out=[0]*(N+1)
    for m,p in B.items():
        for d in m: mulcas(p,d)
        out=[x+y for x,y in zip(out,p)]
    return out
if __name__=='__main__':
    from multiprocessing import Pool
    with Pool() as p: print('S1 through t^%d, rho = 0..12:'%N,p.map(left,range(13))==p.map(right,range(13)))
