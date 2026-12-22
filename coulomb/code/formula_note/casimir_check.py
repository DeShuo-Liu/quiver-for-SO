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
