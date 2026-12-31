"""The seven non-normal closures: Higgs branch of the chain against the Coulomb branches C(Q) = normalisation, C(L) = double cover of the closure of mu, C(Q_mu) = closure of mu.
usage: compare.py K    all comparisons are made for graded representations through t^(2K)"""
import sys
from higgs import *
from orbits import closure, dims, normal, odd, steps

K = int(sys.argv[1])
for ty, n, la in SEVEN:
    (x, y, mu, J), = steps(ty, la); s = x if ty != 'C' else y; c = x-1                     # c = the Sp node between x and y, s = the O node next to it
    r = ranks(la)+[0]; assert r[c-1]+r[c+1] == 2*r[c]                                      # Sp(k) with exactly 2k flavours
    Q, M = normal(ty, n, la, K), normal(ty, n, mu, K); L = add((1, M), (1, odd(ty, n, mu, J, K))); C = closure(ty, n, la, K)
    full = graded(ty, n, la, K); plus, minus = one_node(ty, n, la, K, s); low = one_node(ty, n, mu, K, s)[0]
    print('%s %s -> %s:  %s' % (name(ty, n), la, mu, show(ty, la, {c: ' (c)', s: ' (sigma)'})))
    for text, ok, h in (('O(n) at sigma  = Q - L + Q_mu = closure    ', full == C == add((1, Q), (-1, L), (1, M)), full), ('SO(n) at sigma = 2 Q - L                   ', plus == add((2, Q), (-1, L)), plus),
                        ('det = -1 part  = 2 Q_mu - L                ', minus == add((2, M), (-1, L)), minus), ('chain of mu with SO(n) at sigma = L        ', low == L, low),
                        ('chain of mu with O(n) at sigma = Q_mu      ', graded(ty, n, mu, K) == M, M), ('Q                                          ', True, Q)):
        print('  %s %s %s' % (text, ok, dims(ty, n, h)), flush=True)
