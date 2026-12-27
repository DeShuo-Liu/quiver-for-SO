"""Functions on the closure of (3,2^2) of so(7) from its definition: the number of independent polynomials of degree k
in the 21 entries of A, by the rank of all monomials at random points of the orbit modulo a prime. The same for the 28
entries of M on the closure of (2^4) of so(8), of which A is a 7x7 block.  Usage: python3 rank_check.py 3"""
import random
import sys
from itertools import combinations, combinations_with_replacement
from flint import nmod_mat

p = 2147483629                                          # p = 1 mod 4
random.seed(5)
i4 = next(x for x in (pow(g, (p-1)//4, p) for g in range(2, 50)) if x*x % p == p-1)


def reflect(v, w):
    c = 2*sum(a*b for a, b in zip(v, w))*pow(sum(a*a for a in v), p-2, p) % p
    return [(b-c*a) % p for a, b in zip(v, w)]


def point():
    """M = sum c_ij v_i ^ v_j with v_i in a random isotropic 4-space of one of the two families: M^2 = 0"""
    L = [[1 if k == 2*j else i4 if k == 2*j+1 else 0 for k in range(8)] for j in range(4)]
    for _ in range(8):                                  # an even number of reflections keeps the family
        w = [random.randrange(p) for _ in range(8)]
        L = [reflect(w, v) for v in L]
    M = [[0]*8 for _ in range(8)]
    for i, j in combinations(range(4), 2):
        c = random.randrange(p)
        for a in range(8):
            for b in range(8): M[a][b] = (M[a][b]+c*(L[i][a]*L[j][b]-L[j][a]*L[i][b])) % p
    return M


def count(k, entries, enough):
    rows = []
    for _ in range(enough+30):
        M = point()
        x = [M[a][b] for a, b in entries]
        row = []
        for m in combinations_with_replacement(x, k):
            v = 1
            for y in m: v = v*y % p
            row.append(v)
        rows.append(row)
    return nmod_mat(rows, p).rank()


if __name__ == '__main__':
    M = point()
    assert all(sum(M[a][c]*M[c][b] for c in range(8)) % p == 0 for a in range(8) for b in range(8))
    A = nmod_mat([r[:7] for r in M[:7]], p)
    print('ranks of A, A^2, A^3:', A.rank(), (A*A).rank(), (A*A*A).rank(), '-> type (3,2,2)')
    for k in range(1, int(sys.argv[1])+1):              # the number of points exceeds the rank expected for 28 entries
        print('degree', k, ': in A', count(k, list(combinations(range(7), 2)), (0, 28, 335, 2492)[k]),
              ', in M', count(k, list(combinations(range(8), 2)), (0, 28, 335, 2492)[k]), flush=True)
