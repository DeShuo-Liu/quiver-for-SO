"""Every quiver of section 2b of coulomb/new_quivers_summary is, term by term, the chain of section 2 for the same orbit.

The pair Sp(r)_k ~ SO(2R)_{-2k} has one common flux with s = min(r,R) entries and contributes to 2 Delta
   -2 sum_{i<j} |m_i +- m_j|  +  (2k - 2 - 2|r-R|) sum_i |m_i|,
with the dressing factor of SO(2R) if R <= r and that of Sp(r) if R > r.  The neighbour of the larger node gets 2|r-R| half-hypers more.
So the pair is one node: SO(2R) with 2k - 2 - 2|r-R| half-hypers, or Sp(r) with 2k + 2 - 2|r-R|.  In the same way O(2r) with its own parity and
f half-hypers is Sp(r) with f + 4.  The program does these replacements and compares the nodes with rule.py."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [HERE, os.path.join(HERE, '..', 'nonspecial_orbits')]
from brane import pick, largest
from csm_quiver import text
from rule import predicted, orbits, special, show, text as chain_text

def collapse(q):
    """replace the pair by one node; returns the list of (kind, rank, half-hypers)"""
    out = []; carry = 0
    for b in q:
        if b[0] == 'SO': out.append(['d', b[1] // 2, carry]); carry = 0
        elif b[0] == 'Sp': out.append(['c', b[1], carry]); carry = 0
        else:
            r, R, k = (b[1], b[2] // 2, b[3]) if b[0] == 'SpSO' else (b[2], b[1] // 2, b[3])
            d = abs(r - R); node = ['d', R, 2 * k - 2 - 2 * d] if R <= r else ['c', r, 2 * k + 2 - 2 * d]
            node[2] += carry; carry = 0
            if d and (r > R) == (b[0] == 'SpSO'): out[-1][2] += 2 * d       # the larger node is on the left
            elif d: carry = 2 * d
            out.append(node)
    assert carry == 0
    return [tuple(x) for x in out]

def normal(nodes, strings):
    own = {s[0] for s in strings if len(s) == 1}
    return [('c', r, f + 4) if i in own else (t, r, f) for i, (t, r, f) in enumerate(nodes)], [s for s in strings if len(s) > 1]

if __name__ == '__main__':
    found = []; bad = 0
    for n in range(2, 10):
        for k in range(1, n + 1):
            lam = largest(2 * n + 1, 2 * k)
            if special('so', lam): continue
            q = pick(n, k); _, nodes, strings = predicted(lam); same = (collapse(q), []) == normal(nodes, strings); bad += not same; found.append(2 * n + 1)
            print('so(%d) %s\n   %s\n   %s %s' % (2 * n + 1, show(lam), text(q), 'the same terms as' if same else 'DIFFERENT from', chain_text(nodes, strings)))
    print('%d quivers, %d differ;  up to so(17): %d of the %d non-special orbits' % (len(found), bad, sum(N <= 17 for N in found), sum(len(orbits(N, 'ns')) for N in range(5, 18))))
