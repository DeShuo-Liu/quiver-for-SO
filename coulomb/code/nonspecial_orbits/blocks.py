"""What the ranks of the chains mean: 2 r_n of rule.py is the number of non-zero eigenvalues of the upper left n x n block of a generic
matrix of the orbit.  Checked for every orbit of so(5) to so(LAST) with a random matrix of the orbit over the field with P elements:
X = Q X_0 Q^T with X_0 antisymmetric of the given Jordan type and Q a random orthogonal matrix; characteristic polynomials mod P.
The same loop checks the short form of the box rule: f_n = 4 r_n - 2 - 2 r_{n-1} - 2 r_{n+1}, the number of half-hypers that balances
SO(2 r_n); so every node of every chain is balanced.

usage:  python3 blocks.py LAST"""
import random, sys, time
from jm import transpose
from rule import chain, orbits, show, predicted

P = 998244353                        # a prime = 1 mod 4, so -1 has a square root
I = pow(3, (P - 1) // 4, P); assert I * I % P == P - 1

def mul(A, B):
    C = list(zip(*B)); return [[sum(x * y for x, y in zip(r, c)) % P for c in C] for r in A]

def inverse(A):
    n = len(A); M = [r[:] + [int(i == j) for j in range(n)] for i, r in enumerate(A)]
    for c in range(n):
        p = next(i for i in range(c, n) if M[i][c]); M[c], M[p] = M[p], M[c]; v = pow(M[c][c], P - 2, P); M[c] = [x * v % P for x in M[c]]
        for i in range(n):
            if i != c and M[i][c]: k = M[i][c]; M[i] = [(x - k * y) % P for x, y in zip(M[i], M[c])]
    return [r[n:] for r in M]

def element(p):
    """an antisymmetric matrix with Jordan blocks p"""
    N = sum(p); X = [[0] * N for _ in range(N)]; pairs = []; o = 0; q = list(p)
    while q:
        a = q.pop(0)
        if a % 2:                    # one block: X e_i = e_{i+1}, form B(e_i, e_{a+1-i}) = (-1)^i
            for i in range(a - 1): X[o + i + 1][o + i] = 1
            pairs += [(o + i, o + a - 1 - i, (-1) ** i) for i in range((a + 1) // 2)]; o += a
        else:                        # two blocks: U + U^*, X = (A, -A^T)
            q.remove(a)
            for i in range(a - 1): X[o + i + 1][o + i] = 1; X[o + a + i][o + a + i + 1] = P - 1
            pairs += [(o + i, o + a + i, 1) for i in range(a)]; o += 2 * a
    T = []; half = pow(2, P - 2, P)  # columns: an orthonormal basis
    for i, j, s in pairs:
        v = [0] * N
        if i == j: v[i] = 1 if s == 1 else I; T.append(v)
        else:
            w = [0] * N; v[i] = 1; v[j] = half * s % P; w[i] = I; w[j] = (-I * half * s) % P; T += [v, w]
    T = [list(r) for r in zip(*T)]; Y = mul(mul(inverse(T), X), T)
    assert all((Y[i][j] + Y[j][i]) % P == 0 for i in range(N) for j in range(N))
    A = [[0] * N for _ in range(N)]
    for i in range(N):
        for j in range(i): A[i][j] = random.randrange(P); A[j][i] = P - A[i][j]
    one = lambda s: [[(int(i == j) + s * A[i][j]) % P for j in range(N)] for i in range(N)]
    Q = mul(one(-1), inverse(one(1))); return mul(mul(Q, Y), [list(r) for r in zip(*Q)])

def nonzero_eigenvalues(M):
    """n minus the multiplicity of 0 in the characteristic polynomial (Hessenberg form)"""
    n = len(M); M = [r[:] for r in M]
    for c in range(n - 2):
        p = next((i for i in range(c + 1, n) if M[i][c]), None)
        if p is None: continue
        M[c + 1], M[p] = M[p], M[c + 1]
        for r in M: r[c + 1], r[p] = r[p], r[c + 1]
        v = pow(M[c + 1][c], P - 2, P)
        for i in range(c + 2, n):
            k = M[i][c] * v % P
            if k:
                M[i] = [(x - k * y) % P for x, y in zip(M[i], M[c + 1])]
                for r in M: r[c + 1] = (r[c + 1] + k * r[i]) % P
    pol = [[1]]
    for k in range(1, n + 1):
        q = [0] + pol[k - 1]; q = [(x - M[k - 1][k - 1] * y) % P for x, y in zip(q, pol[k - 1] + [0])]; t = 1
        for i in range(k - 1, 0, -1):
            t = t * M[i][i - 1] % P; c = t * M[i - 1][k - 1] % P
            for a, y in enumerate(pol[i - 1]): q[a] = (q[a] - c * y) % P
        pol.append(q)
    return n - next(i for i, x in enumerate(pol[n]) if x)

if __name__ == '__main__':
    random.seed(1); last = int(sys.argv[1]); t0 = time.time(); n_orb = n_blk = bad = 0
    for N in range(5, last + 1):
        for p in orbits(N, 'all'):
            X = element(p); cols = transpose(p); r, f = chain(p)[1:]; n_orb += 1
            for n in range(2, N):
                R = (p[0] - 1) * (N - n) - sum(max(0, N - n - c) for c in cols); g = nonzero_eigenvalues([row[:n] for row in X[:n]]); n_blk += 1
                bad += g != 2 * (R // 2) or r[n] != R // 2 or f[n] != 4 * r[n] - 2 - 2 * r[n - 1] - 2 * r[n + 1]
                if g != 2 * (R // 2): print('so(%d) %s n = %d: %d, R = %d' % (N, show(p), n, g, R))
            for i, (t, k, b) in enumerate(predicted(p)[1]):
                ns = predicted(p)[0]; h = b + sum(2 * r[m] for m in (ns[i] - 1, ns[i] + 1) if m < N); bad += h != 4 * k + (2 if t == 'c' else -2)
    print('so(5) to so(%d): %d orbits, %d blocks, %d mismatches  %.0fs' % (last, n_orb, n_blk, bad, time.time() - t0))
