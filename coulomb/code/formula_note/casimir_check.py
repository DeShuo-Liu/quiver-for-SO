"""Check the dressing rule against the definition  P(t;m) = (1-t^2)^(-k) / sum_{w in W_m} t^(2 l(w)),
where W_m is the stabiliser of the flux m in the Weyl group and l its length function
(number of positive roots alpha with alpha(m)=0 that w sends to negative roots)."""
import itertools
from fractions import Fraction as Fr
from mf import casimirs
def weyl(tp, k):
    for perm in itertools.permutations(range(k)):
        if tp == 'u':
            yield perm, (1,) * k
            continue
        for sg in itertools.product((1, -1), repeat=k):
            if tp == 'd' and sg.count(-1) % 2: continue
            yield perm, sg
def act(w, v):
    perm, sg = w
    return tuple(sg[i] * v[perm[i]] for i in range(len(v)))
def pos_roots(tp, k):
    R = []
    for i in range(k):
        for j in range(i + 1, k):
            a = [0] * k; a[i] = 1; a[j] = -1; R.append(tuple(a))
            if tp != 'u':
                a = [0] * k; a[i] = 1; a[j] = 1; R.append(tuple(a))
    if tp == 'b':
        for i in range(k):
            a = [0] * k; a[i] = 1; R.append(tuple(a))
    if tp == 'c':
        for i in range(k):
            a = [0] * k; a[i] = 2; R.append(tuple(a))
    return R
def is_pos(a):
    for x in a:
        if x: return x > 0
    return False
def polymul(a, b):
    c = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b): c[i + j] += x * y
    return c
bad = 0; n = 0
for tp in 'dbcu':
    for k in (1, 2, 3, 4):
        R = pos_roots(tp, k)
        vals = range(-2, 3)
        for m in itertools.product(vals, repeat=k):
            if not all(m[i] >= m[i + 1] for i in range(k - 1)): continue
            if tp in 'bc' and m[-1] < 0: continue
            if tp == 'd' and not all(m[i] >= abs(m[i + 1]) for i in range(k - 1)): continue
            R0 = [a for a in R if sum(x * y for x, y in zip(a, m)) == 0]
            # Poincare polynomial of W_m in q = t^2
            poin = {}
            for w in weyl(tp, k):
                if act(w, m) != tuple(m): continue
                l = sum(1 for a in R0 if not is_pos(act(w, a)))
                poin[l] = poin.get(l, 0) + 1
            P = [poin.get(i, 0) for i in range(max(poin) + 1)]
            # prediction: prod (1-q^d)/(1-q) over the Casimir degrees
            pred = [1]
            for d in casimirs(tp, tuple(m)):
                pred = polymul(pred, [1] * d)
            n += 1
            if pred != P:
                bad += 1; print('DIFFERENT', tp, k, m, P, pred)
print('fluxes tested', n, 'mismatches', bad)

# ---- nodes o_k and the factor with a reflection inserted (sections 2 and 4 of the note), by Molien's formula in exact arithmetic
# d_k with flux m, W_m its stabiliser in the Weyl group of SO(2k), W'_m the one in the group of all signed permutations:
#   P_-(t;m) = 1/|W_m| sum over w in W'_m but not in W_m of 1/det(1 - t^2 w),      P_o(t;m) = 1/|W'_m| sum over W'_m of 1/det(1 - t^2 w)
def det(M):
    M = [r[:] for r in M]; n = len(M); d = Fr(1)
    for i in range(n):
        p = next((r for r in range(i, n) if M[r][i]), None)
        if p is None: return Fr(0)
        if p != i: M[i], M[p] = M[p], M[i]; d = -d
        d *= M[i][i]
        for r in range(i + 1, n):
            f = M[r][i] / M[i][i]
            for c in range(i, n): M[r][c] -= f * M[i][c]
    return d
bad = 0; n = 0
for k in (1, 2, 3, 4):
    for m in itertools.product(range(0, 3), repeat=k):
        if not all(m[i] >= m[i + 1] for i in range(k - 1)): continue
        stab = [w for w in weyl('b', k) if act(w, m) == tuple(m)]; even_w = [w for w in stab if w[1].count(-1) % 2 == 0]
        for q in (Fr(1, 3), Fr(2, 7), Fr(-3, 5), Fr(1, 11), Fr(4, 9)):                                  # q = t^2
            inv = {}
            for w in stab:
                M = [[Fr(int(i == j)) - (q * w[1][i] if w[0][i] == j else 0) for j in range(k)] for i in range(k)]
                inv[w] = 1 / det(M)
            U = Fr(1)                                                                                     # equal non-zero values
            for v in set(m) - {0}:
                for d in range(1, m.count(v) + 1): U /= 1 - q ** d
            r = m.count(0); Z = Fr(1)
            for i in range(1, r): Z /= 1 - q ** (2 * i)
            minus = U * Z / (1 + q ** r) if r else Fr(0)
            o = U * Z / (1 - q ** (2 * r)) if r else U
            ok = (sum(x for w, x in inv.items() if w not in even_w) / len(even_w) == minus and sum(inv.values()) / len(stab) == o)
            n += 1; bad += not ok
print('nodes o_k and the factor with a reflection: tests', n, 'mismatches', bad)
