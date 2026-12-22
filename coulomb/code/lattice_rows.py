"""The flux lattice of rows 1 to 12 of coulomb/new_quivers_summary, by enumeration (section 4 of that note).

All fluxes of a node lie in one class Z + s.  Every choice of s = 0, 1/4, 1/2, 3/4 for the nodes of a quiver is put to two tests:
  allowed    every root of every node and every weight k w + w' of every edge (k = 2 on a double edge, w on the long node) is an integer
  standard   every weight of every box is an integer as well, so that no background flux is needed for the flavour symmetry
Finer classes are not possible: the roots of c_k and of d_k (k > 1) need 2 s = 0, and an edge to such a node leaves s = 0, 1/4, 1/2 or 3/4.
Every allowed choice is summed with ospdp.hs, and all sets of choices that contain the integer one and add up to the target are listed.
'table' is the set that the note sums.

usage:  python3 lattice_rows.py        all rows through t^8, about a minute"""
import itertools, sys, time
from ospdp import hs
import newquivers_checks as T

def passes(t, e, f, s):
    """s: classes in units of 1/4; returns (allowed, standard)"""
    for x, h in zip(t, s):
        if x[0] == 'b' and h: return False, False                                         # short roots of SO(2k+1): one flux
        if (x[0] == 'c' or (x[0] == 'd' and x != 'd1')) and 2 * h % 4: return False, False  # 2 m_i, or m_i + m_j and m_i - m_j
    for ed in e:
        a, b = ed[0], ed[1]; k = ed[2] if len(ed) > 2 else 1; uu = len(ed) > 3
        if (k * s[a] - s[b]) % 4 or (not uu and (k * s[a] + s[b]) % 4): return False, False  # weights +-k w +- w'
        if not uu and t[a][0] == 'b' and s[b]: return False, False                        # weight 0 of a b node
        if not uu and t[b][0] == 'b' and k * s[a] % 4: return False, False
    return True, not any(f[i] and s[i] for i in range(len(t)))

CLASS = {0: '', 1: '(1/4)', 2: '(1/2)', 3: '(3/4)'}
def name(t, s): return ' '.join(x + CLASS[h] for x, h in zip(t, s))

def run(row, title, t, e, f, table, target, K, cut, double_short):
    t0 = time.time(); n = len(t); ok = []; free = 0
    for s in itertools.product((0, 1, 2, 3), repeat=n):
        a, b = passes(t, e, f, s)
        if a: ok.append((s, b)); free += b
    ser = {}
    for s, b in ok:
        r = hs(t, e, f, N=2 * K, B=K + 1, Bs=[2 * (K + 1) if i in double_short else K + 1 for i in range(n)], shifts=[h / 4 for h in s])
        assert isinstance(r, list)
        ser[s] = r
    tar = T.interleave(target)[:2 * K + 1]; zero = (0,) * n; others = [s for s in ser if s != zero]; hits = []
    for m in range(len(others) + 1):
        for c in itertools.combinations(others, m):
            if [sum(x) for x in zip(ser[zero], *(ser[s] for s in c))] == tar: hits.append({zero, *c})
    tab = {tuple(2 * int(i in h) for i in range(n)) for h in table}
    print('%s  %s' % (row, title))
    print('   %d choices of classes; %d allowed, %d of them standard' % (4 ** n, len(ok), free)); label = {s: 'copy %d' % i for i, (s, b) in enumerate(ok)}
    for s, b in ok: print('   %s  %-62s %s%s' % (label[s], name(t, s), ser[s][0::2] if not any(ser[s][1::2]) else ser[s], '' if b else '   box weights half-odd'))
    print('   sets that give the target through t^%d: %s; the table sums %d of %d: %s   %.0fs' % (2 * K,
          '; '.join('{' + ', '.join(label[s][5:] for s in sorted(h)) + '}' for h in hits) or 'none',
          len(tab), len(ok), 'AGREES' if tab in hits else 'DIFFERS', time.time() - t0), flush=True)
    return row, len(ok), free, len(tab), tab in hits, len(hits)

if __name__ == '__main__':
    K = 4; R = []
    print('Behind a node: the class of its fluxes, (1/2) for Z + 1/2, nothing for Z.\n')
    for n in (3, 4, 5):
        t, e, f = T.row1_quiver(n); L = len(t) - 2
        R.append(run('row 1, so(%d)' % (2 * n + 1), 'long c1 next to the last node', t, e, f, [[], [L]], T.minimal(2 * n + 1, K), K, None, set(range(len(t))) - {L}))
    R.append(run('row 2', 'c1 with d1, d1 and => d1', ['c1', 'd1', 'd1', 'd1'], [(0, 1), (0, 2), (0, 3, 2)], [0] * 4, [[], [0, 1, 2]], T.minimal(7, K), K, None, {3}))
    R.append(run('row 3', 'd2[c1] => c1 - d1', ['c1', 'd2', 'd1'], [(1, 0, 2), (0, 2)], [0, 2, 0], [[], [1]], T.minimal(7, K), K, None, {0, 2}))
    R.append(run('row 4', 'd1 => c1 <= d2[c1]', ['c1', 'd1', 'd2'], [(1, 0, 2), (2, 0, 2)], [0, 0, 2], [[], [1], [2], [1, 2]], T.minimal(7, K), K, None, {0}))
    R.append(run('row 5', 'd1 <= c1 - d2 => c1 - d1', ['c1', 'd2', 'c1', 'd1', 'd1'], [(0, 3, 2), (0, 1), (1, 2, 2), (2, 4)], [0] * 5, [[], [0, 1]], T.minimal(9, K), K, None, {2, 3, 4}))
    R.append(run('row 6', 'd1 - c1 - d2[c1] - c1 - d1', ['d1', 'c1', 'd2', 'c1', 'd1'], [(0, 1), (1, 2), (2, 3), (3, 4)], [0, 0, 2, 0, 0], [[], [0, 1, 2, 3, 4]], T.minimal(9, K), K, None, set()))
    R.append(run('row 7', 'd2 with legs c1 - d1, c1 - d1, c1 => d1', ['d2', 'c1', 'd1', 'c1', 'd1', 'c1', 'd1'], [(0, 1), (1, 2), (0, 3), (3, 4), (0, 5), (5, 6, 2)], [0] * 7,
                 [[], [0, 1, 2, 3, 4, 5]], T.minimal(11, K), K, None, {6}))
    R.append(run('row 8', 'd1 - c1 - d2 - c2 - d3(- c1) => c1 - d1', ['d1', 'c1', 'd2', 'c2', 'd3', 'c1', 'c1', 'd1'], [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (4, 6, 2), (6, 7)], [0] * 8,
                 [[], [0, 1, 2, 3, 4, 5]], T.height_two(11, 2, K), K, None, {6, 7}))
    R.append(run('row 9', 'u1 - u2 - u3 => c1 - d1', ['u1', 'u2', 'u3', 'c1', 'd1'], [(0, 1, 1, 'uu'), (1, 2, 1, 'uu'), (2, 3, 2), (3, 4)], [0] * 5, [[], [0, 1, 2]], T.height_two(9, 2, K), K, None, {3, 4}))
    for n in (2, 3, 4):
        t, e, f = T.row10_quiver(n)
        R.append(run('row 10, so(%d)' % (2 * n + 1), 'd1 <= c1 => c1[b0] - ...', t, e, f, [[], [1]], T.next_to_minimal(2 * n + 1, K), K, None, set(range(len(t))) - {1}))
    for n in (3, 4):
        t, e, f = T.chain_tail(n); L = len(t); t = t + ['c1', 'd1', 'd1']; e = e + [(L, L - 1, 2), (L, L + 1), (L, L + 2)]; f = f + [0, 0, 0]
        R.append(run('row 11, so(%d)' % (2 * n + 2), 'long c1 with two ordinary legs d1', t, e, f, [[], [L, L + 1, L + 2]], T.minimal(2 * n + 2, K), K, None, set(range(L))))
    for n in (4, 5):
        t, e, f = T.row12_quiver(n); M = len(t) - 2
        R.append(run('row 12, so(%d)' % (2 * n), 'a long c1 at each end', t, e, f, [[], [1], [M], [1, M]], T.minimal(2 * n, K), K, None, set(range(len(t))) - {1, M}))
    print('\nrow              allowed   standard   summed   target reached by the table   sets that reach it')
    for r, a, b, c, d, h in R: print('%-16s %-9d %-10d %-8d %-29s %d' % (r, a, b, c, 'yes' if d else 'NO', h))
    print('all rows agree' if all(x[4] for x in R) else 'SOME ROW FAILS')
