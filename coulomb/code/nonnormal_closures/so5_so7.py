"""so(5), and rule (1) of the note for (3,2^2) of so(7), run as printed.

Quiver SO(2)_u - Sp(1)_n - SO(4)_(m1,m2)[2] - Sp(1)_n' - SO(2)_v.  Usage: python3 so5_so7.py [K], through t^(2K).
"""
import sys
from math import comb
import numpy as np
from osp import series, even, average, fluxes, vec, edge, dress, mul
from orbits import normal, closure

K = int(sys.argv[1]) if len(sys.argv) > 1 else 22
Q7 = [('D', 1, 0), ('C', 1, 0), ('D', 2, 2), ('C', 1, 0), ('D', 1, 0)]
L7 = [('D', 1, 0), ('C', 1, 1), ('B', 1, 0), ('C', 1, 1), ('D', 1, 0)]


def rule(T, odd, extra=True):
    """sum of t^(2 Delta) P, with P -> t^(2z) P where odd(n, m1, n') is true"""
    B, off = T//2, 4*(T//2)
    end = []                                            # SO(2) and Sp(1) at fixed n, summed over the SO(2) flux
    for n in range(B+1):
        s = np.zeros(T+1, dtype=object)
        for u in range(-B, B+1):
            d = edge('D', (u,), 'C', (n,))
            if d <= T: s[d:] += dress('D', (u,), T)[:T+1-d]
        end.append(mul(s, dress('C', (n,), T)))
    H = np.zeros(T+1, dtype=object)
    for m in fluxes('D', 2, B):
        w, z = vec('D', m)+2*sum(map(abs, m)), m.count(0)
        side = [np.zeros(2*T+off+1, dtype=object) for _ in range(2)]     # n even, n odd; exponents shifted by off
        for n in range(B+1):
            e = edge('D', m, 'C', (n,))+vec('C', (n,))+off
            if e <= T+off: side[n % 2][e:e+T+1] += end[n]
        tot = np.zeros(T+1, dtype=object)
        for a in (0, 1):
            for b in (0, 1):
                x = 2*z if extra and odd(a, m[0], b) else 0
                for i in np.flatnonzero(side[a]):
                    for j in np.flatnonzero(side[b]):
                        d = i+j-2*off+w+x
                        if d <= T: tot[d] += side[a][i]*side[b][j]
        H += mul(tot, dress('D', m, T))
    return even([int(x) for x in H])


def numerator(h, d): return [sum((-1)**j*comb(d, j)*h[i-j] for j in range(min(i, d)+1)) for i in range(len(h))]


if __name__ == '__main__':
    print('so(5): closure against normalisation through t^16')
    for la in [(5,), (3, 1, 1), (2, 2, 1)]:
        a, b = normal(5, la, 8), closure(5, la, 8)
        print('  ', la, b, 'normal' if a == b else 'NOT normal')
    Q5 = [('D', 1, 0), ('C', 1, 2), ('D', 1, 0)]
    h = series(Q5, 16)
    print('   SO(2)-Sp(1)[2]-SO(2)', even(h), '= minimal orbit of so(6):', even(h) == normal(6, (2, 2, 1, 1), 8))
    o = even(average(h, series(Q5, 16, reflect={2})))
    print('   SO(2)-Sp(1)[2]-O(2) ', o, '= closure of (3,1^2):', o == closure(5, (3, 1, 1), 8))
    print('(3,2^2) of so(7), through t^%d' % (2*K))
    c, nrm = closure(7, (3, 2, 2), K), normal(7, (3, 2, 2), K)
    usual = rule(2*K, None, extra=False)
    r1 = rule(2*K, lambda n, m1, k: (n+m1) % 2)
    r2 = rule(2*K, lambda n, m1, k: (k+m1) % 2)
    print('   usual formula', usual[:8], '= normalisation:', usual == nrm == even(series(Q7, 2*K)))
    print('   rule (1)     ', r1[:8], '= closure:', r1 == c, "| with n'+m1:", r2 == c)
    print('   numerators over (1-t^2)^12: usual', numerator(usual, 12)[:8], 'rule (1)', numerator(r1, 12)[:8],
          '| all higher ones vanish:', not any(numerator(usual, 12)[7:]+numerator(r1, 12)[7:]))
    Lo = even(average(series(L7, 2*K), series(L7, 2*K, reflect={4})))
    l = even(series(L7, 2*K))
    print('   L = minimal orbit of so(8):', l == normal(8, (2, 2, 1, 1, 1, 1), K), '| L with O(2) = (3,1^4):', Lo == normal(7, (3, 1, 1, 1, 1), K),
          '| Q - L + L_O = closure:', [x-y+z for x, y, z in zip(usual, l, Lo)] == c)
    print('O(2) or O(4) in Q, usual formula, through t^12 (closure', c[:7], ')')
    q = series(Q7, 12)
    for R, name in [({4}, 'O(2) at one end'), ({0, 4}, 'both ends, one common reflection'), ({2}, 'O(4)'),
                    ({2, 4}, 'O(4) and one O(2), common'), ({0, 2, 4}, 'all three, common')]:
        print('  ', name.ljust(33), even(average(q, series(Q7, 12, reflect=R))))
