"""The closure of (3^2,1^6) itself.  Its only quiver, the closed ring Q, gives the normalisation, because a Coulomb branch is normal.  This is the rule of ../nonnormal_closures, used there for sp(4) and sp(5):
let L be the ring with one Sp(1) node in place of the two Sp(1) nodes that are joined by the edge counted twice, and M the quiver no. 1 of the orbit (2^4,1^4) just below.  Then
     H[closure] = H[Q] - H[L] + H[M],     H[L] = double cover of (2^4,1^4),     H[L] - H[M] = the copy of M with half-odd fluxes on its long node
The series of the closure comes from the quotient of Kraft and Procesi, [Sp(6)] - O(4) - Sp(1), computed by ../nonnormal_closures/all/orbits.py.  No Coulomb branch is used there.
All series are compared as rational functions, at two points of the field with 2^61-1 elements.  About three minutes and 2.5 GB, nearly all of it for the closure through t^42, which fixes its numerator."""
import sys,os
from math import comb
from sp6 import *
from quivers import copies as lattice
sys.path.append(os.path.join(HERE,'..','nonnormal_closures','all'))
import orbits
def H(q): a,b,c=q.split('|'); return values(nodes(a),edges(b),lattice(c))
def plus(*t): return tuple(sum(c*v[i] for c,v in t)%P for i in (0,1))
Q=H('d2 d2 c1 c1 d2 c1 d1 c1 c2 d3 c1 c2 | 0-2 2=3 3-4 4-5 5-6 4-7 7-1 0-8 8-9 9-10 9-11 11-1 | 000000000000 111111111111')
L=H('d2 d2 c1 d2 c1 d1 c1 c2 d3 c1 c2 | 0-2 2-3 3-4 4-5 3-6 6-1 0-7 7-8 8-9 8-10 10-1 | 00000000000 11111111111')
M=H('u4 u4 u4[1] u3 u2 u1 | 0>1 1-2 2-3 3-4 4-5 | 000000')
O=H('u4 u4 u4[1] u3 u2 u1 | 0>1 1-2 2-3 3-4 4-5 | 100000')
print('Q = normalisation of (3^2,1^6):',Q==orbit('sp6_3.3.1.1.1.1.1.1'))
print('L = double cover of (2^4,1^4):',L==cover('sp6_2.2.2.2.1.1.1.1~0'))
print('M = closure of (2^4,1^4):',M==orbit('sp6_2.2.2.2.1.1.1.1'))
print('L - M = half-odd copy of M:',plus((1,L),(-1,M))==O,flush=True)
K=21; d=38; D=orbits.dims('C',6,orbits.closure('C',6,(3,3,1,1,1,1,1,1),K)); num=[sum((-1)**j*comb(d,j)*D[k-j] for j in range(k+1)) for k in range(K+1)]
print('closure, coefficients of t^2, t^4, ...:',D[1:7]); assert not any(num[-2:])
while not num[-1]: num.pop()
print('numerator over (1-t^2)^%d:'%d,num); C=[]
for v in (V1,V2): x=pow(v,MM,P); C.append(sum(c*pow(x,i,P) for i,c in enumerate(num))%P*inv(pow(1-x,d,P))%P)
print('Q - L + M = closure:',plus((1,Q),(-1,L),(1,M))==tuple(C))
