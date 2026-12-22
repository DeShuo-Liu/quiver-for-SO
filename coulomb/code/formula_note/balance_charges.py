"""(1) Balance: 2*Delta at the flux (1,0,..,0) of one node, all other fluxes zero, against 2 + h - h0.
   (2) Example 2: the bare monopoles with Delta = 1 and their charges (a+b, a-b, f)."""
from mf import pm, V, A
from fractions import Fraction as Fr
def unit(k): return (1,) + (0,) * (k - 1)
def zero(k): return (0,) * k
def check(name, nodes, D2, hs):
    h0 = {'d': lambda r: 4*r-2, 'b': lambda r: 4*r, 'c': lambda r: 4*r+2, 'u': lambda r: 2*r}
    out = []
    for i, (tp, k) in enumerate(nodes):
        ms = [zero(kk) for _, kk in nodes]; ms[i] = unit(k)
        d = D2(*ms)                                   # 2*Delta (fluxes not doubled here: integer fluxes)
        pred = 2 + hs[i] - h0[tp](k)
        out.append('%s%d: 2Delta=%d, h=%d, h0=%d %s' % (tp, k, d, hs[i], h0[tp](k), 'ok' if d == pred else 'MISMATCH'))
    print(name); print('   ' + '; '.join(out))
# Example 1
check('Example 1', [('d',1),('c',1),('d',2),('c',1),('d',1)],
      lambda a,n,p,n2,a2: pm(n[0],a[0])-4*abs(n[0])+sum(pm(n[0],x) for x in p)+V('d',p)+2*A(p)+sum(pm(n2[0],x) for x in p)-4*abs(n2[0])+pm(n2[0],a2[0]),
      [2, 2+4, 2+2+2, 4+2, 2])
# Example 2: c1(n), d1(a), d1(b), short d1(f)
check('Example 2', [('c',1),('d',1),('d',1),('d',1)],
      lambda n,a,b,f: -4*abs(n[0])+pm(n[0],a[0])+pm(n[0],b[0])+pm(2*n[0],f[0]),
      [2+2+2*2, 2, 2, 2])
# Example 3
check('Example 3', [('d',1),('c',1),('b',1),('c',1),('c',1),('d',1)],
      lambda a,n1,T,n2,N,u: (-4*abs(n1[0])-2*abs(T[0])-4*abs(n2[0])-4*abs(N[0])+abs(n1[0])+abs(n2[0])+pm(n1[0],a[0])
                             +(pm(T[0],n1[0])+abs(n1[0]))+(pm(T[0],n2[0])+abs(n2[0]))+pm(2*N[0],n2[0])+pm(2*N[0],u[0])),
      [2, 2+3+1, 2+2, 3+1+2, 2*2+2*2, 2])
# Example 4
check('Example 4', [('d',1),('c',1),('d',2),('c',2),('d',3),('c',1),('c',1),('d',1)],
      lambda a,n,p,q,x,r,s,rho: (pm(n[0],a[0])-4*abs(n[0])+sum(pm(n[0],pi) for pi in p)+V('d',p)+sum(pm(pi,qj) for pi in p for qj in q)
                                 +V('c',q)+sum(pm(qj,xk) for qj in q for xk in x)+V('d',x)+sum(pm(xk,r[0]) for xk in x)-4*abs(r[0])
                                 +sum(pm(2*xk,s[0]) for xk in x)-4*abs(s[0])+pm(s[0],rho[0])),
      [2, 2+4, 2+4, 4+6, 4+2+2*2, 6, 6+2, 2])
# Example 5 and its so11 relative
check('Example 5', [('d',1),('c',1),('d',2),('d',2),('c',1),('d',1)],
      lambda a,n,p,q,n2,a2: (pm(n[0],a[0])-4*abs(n[0])+sum(pm(n[0],x) for x in p)+V('d',p)+sum(pm(x,y) for x in p for y in q)+V('d',q)
                             +sum(pm(n2[0],y) for y in q)-4*abs(n2[0])+pm(n2[0],a2[0])),
      [2, 2+4, 2+4, 4+2, 4+2, 2])
check('Example 5 for so11, with two nodes c2[2]', [('d',1),('c',1),('d',2),('c',2),('c',2),('d',2),('c',1),('d',1)],
      lambda a,n,p,s,T,q,n2,a2: (pm(n[0],a[0])+V('c',n)+sum(pm(n[0],x) for x in p)+V('d',p)+sum(pm(x,y) for x in p for y in s)+V('c',s)+2*A(s)
                                 +sum(pm(x,y) for x in s for y in T)+V('c',T)+2*A(T)+sum(pm(x,y) for x in T for y in q)+V('d',q)
                                 +sum(pm(n2[0],y) for y in q)+V('c',n2)+pm(n2[0],a2[0])),
      [2, 2+4, 2+4, 4+2+4, 4+2+4, 4+2, 4+2, 2])
# Example 6; on a node u_r, h counts full hypermultiplets and h0 = 2r
check('Example 6', [('u',1),('u',2),('u',3),('c',1),('d',1)],
      lambda a,b,x,s,r: (sum(abs(a[0]-y) for y in b)+V('u',b)+sum(abs(y-z) for y in b for z in x)+V('u',x)+sum(pm(2*z,s[0]) for z in x)-4*abs(s[0])+pm(s[0],r[0])),
      [2, 1+3, 2+2*2, 6+2, 2])
# (2) charges in Example 2 (doubled fluxes; D2 below returns 4*Delta)
D = lambda n,a,b,f: -4*abs(n)+pm(n,a)+pm(n,b)+pm(2*n,f)
ch = []
for sh in (0, 1):
    for n in range(sh, 14, 2):
        for a in range(-13 + (1 - sh), 14, 2):
            for b in range(-13 + (1 - sh), 14, 2):
                for f in range(-24, 25, 2):
                    if D(n, a, b, f) == 4: ch.append((Fr(a + b, 2), Fr(a - b, 2), Fr(f, 2)))
roots = set()
for i in range(3):
    for s in (1, -1):
        v = [0, 0, 0]; v[i] = s; roots.add(tuple(v))
        for j in range(i + 1, 3):
            for s2 in (1, -1):
                v = [0, 0, 0]; v[i] = s; v[j] = s2; roots.add(tuple(v))
got = sorted(tuple(int(x) if x.denominator == 1 else x for x in c) for c in ch)
print('Example 2: bare monopoles with Delta=1:', len(ch), '; charges (a+b, a-b, f) equal to the 18 roots of so7:', set(got) == roots and len(got) == 18)
