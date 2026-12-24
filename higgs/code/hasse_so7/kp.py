"""Independent comparison: nilpotent orbits of sp_n (2n x 2n) or so_2n with the transverse slices of Kraft and Procesi (1982).
Nothing from the gauge theory enters here except in the final comparison."""
from higgsing import *
from slices import classify

def partitions(n, m=None):
    m = m or n
    if n == 0: yield (); return
    for k in range(min(n, m), 0, -1):
        for p in partitions(n - k, k): yield (k,) + p

def is_eps(lam, eps):
    """eps=+1 orthogonal: even parts with even multiplicity; eps=-1 symplectic: odd parts with even multiplicity"""
    return all(lam.count(p) % 2 == 0 for p in set(lam) if (p % 2 == 0) == (eps == 1))

def leq(a, b):
    L = max(len(a), len(b)); a = a + (0,) * (L - len(a)); b = b + (0,) * (L - len(b)); s = t = 0
    for x, y in zip(a, b):
        s += x; t += y
        if s > t: return False
    return True

def tr(l): return tuple(sum(1 for x in l if x > i) for i in range(l[0])) if l else ()

def kp_type(lam, mu, eps):
    """lam > mu minimal. Remove common first rows and columns, then look up Table I of Kraft-Procesi."""
    lam, mu = list(lam), list(mu)
    while lam and mu and lam[0] == mu[0]: lam.pop(0); mu.pop(0)
    lt, mt = list(tr(lam)), list(tr(mu))
    while lt and mt and lt[0] == mt[0]: lt.pop(0); mt.pop(0); eps = -eps
    lam, mu = tr(lt), tr(mt); N = sum(lam)
    if eps == -1:
        if N == 2: return 'A1'                                             # a
        if lam == (N,) and mu == (N - 2, 2): return f'D{N//2+1}'            # b
        if N % 4 == 2 and lam == (N // 2,) * 2 and mu == (N//2 - 1, N//2 - 1, 2): return f'A{N//2-2}'  # d: sp(4n+2), A_{2n-1}
        if lam == (2,) + (1,) * (N - 2) and mu == (1,) * N: return f'c{N//2}'  # g
    else:
        if N % 2 and lam == (N,) and mu == (N - 2, 1, 1): return f'A{N-2}'     # c: so(2n+1), A_{2n-1}
        if N % 4 == 0 and lam == (N//2,) * 2 and mu == (N//2 - 1, N//2 - 1, 1, 1): return f'2A{N//2-1}'  # e: so(4n), 2 A_{2n-1}
        if lam == (2, 2) + (1,) * (N - 4) and mu == (1,) * N: return f'{"b" if N % 2 else "d"}{N//2}'   # f, h
    raise ValueError((lam, mu, eps))

def special(lam, typ):
    t = tr(lam)
    if typ == 'C': return is_eps(t, -1)
    if typ == 'D': return is_eps(t, -1)
    if typ == 'B': return is_eps(t, 1)

if __name__ == '__main__':
    for name, th in THEORIES.items():
        N = th['N']; eps = -1 if th['first'] == 'O' else 1; ty = types(th['first'], len(th['d']))
        P = [p for p in partitions(N) if is_eps(p, eps)]
        kp = {}
        for a in P:
            below = [b for b in P if b != a and leq(b, a)]
            for b in below:
                if not any(c != b and leq(b, c) for c in below): kp[(b, a)] = kp_type(a, b, eps)
        hg = {}
        for r in leaves(th):
            st, w, W = minimal_steps(r, th)
            for v in st:
                r2 = tuple(x + y for x, y in zip(r, v)); hg[(partition(r, N), partition(r2, N))] = classify(v, w, ty)[0]
        norm = lambda s: {'D3': 'A3', 'b2': 'c2', 'c1': 'A1'}.get(s, s)
        assert set(kp) == set(hg)
        assert all(norm(kp[e]) == norm(hg[e]) for e in kp)
        assert sorted(P) == sorted(partition(r, N) for r in leaves(th))
        print(name, len(P), 'partitions,', len(kp), 'minimal degenerations: same leaves, lines and slices as from Higgsing')
        for (b, a) in sorted(kp, reverse=True): print('   ', show(b), '<', show(a), ' KP:', kp[(b, a)], ' Higgsing:', hg[(b, a)])
        print('  non-special:', [show(p) for p in P if not special(p, 'C' if eps == -1 else 'D')])
