"""second check of the matrix built from the quiver data: the entry X_{n,n+2} is the product formula with simple poles at w_{n+1,j} = +-w_{n,i}, i.e. the standard hypermultiplet bracket,
X_{n,n+2} = sum_{j,+-} u^+-_{n+1,j} g_n(+-w_{n+1,j}) + [n+1 has Z] Z_{n+1} g_n^reg ,   g_n(z) = sum_i ( u+_{n,i}/(z-w_{n,i}) + u-_{n,i}/(z+w_{n,i}) ) + Z_n/z"""
import random
from test_matrix import *
rng=random.Random(5); tot=good=0
for N in range(5,12):
    for l in partitions(N):
        if not ok('so',l) or l[0]==1: continue
        X,w,U=build(l,rng); NN,L,s,r,C=ranks(l)
        for n in range(2,N-1):
            def g(z):
                v=0
                for i,a in enumerate(w[n]): v+=U[n,i][0]*inv(z-a)+U[n,i][1]*inv(z+a)
                return (v+U.get((n,'Z'),0)*inv(z))%P if z%P else None
            v=0
            for j,b in enumerate(w[n+1]): v+=U[n+1,j][0]*g(b)+U[n+1,j][1]*g(P-b)
            if (n+1,'Z') in U:                                             # kernel vector (y,1) of X_{n+1}: y = -(X_n)^{-1} v_n on the nonzero eigenspaces, v_n has no 0-part here
                assert (n,'Z') not in U
                v+=U[n+1,'Z']*sum((U[n,i][0]*inv(P-a)+U[n,i][1]*inv(a))%P for i,a in enumerate(w[n]))
            tot+=1; good+=(v-int(X[n-1,n+1]))%P==0
print('X_{n,n+2} equals the formula in %d of %d cases'%(good,tot))
