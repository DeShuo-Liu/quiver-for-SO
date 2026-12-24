"""Same integral as hilbert.py, organised for the larger ranks: all angles sit on one grid, so
det(1 - t g x h) = prod_{a in A, b in B} F[a,b], a matrix product in the logarithm."""
import numpy as np
from itertools import combinations

def node(tp, m, M, full_O):
    """components: list of (indicator matrix, list of fixed eigenvalues +-1, normalised weight)"""
    h = M // 2; th = 2 * np.pi * (np.arange(h) + .5) / M; c = 2 * np.cos(th)
    def comp(k, dens, fixed):
        if k == 0: return np.zeros((1, h)), fixed, np.ones(1)
        A = np.array(list(combinations(range(h), k)), dtype=int)
        lw = np.zeros(len(A))
        for i in range(k):
            for j in range(i + 1, k): lw += 2 * np.log(abs(c[A[:, i]] - c[A[:, j]]))
            if dens == 'Sp': lw += 2 * np.log(np.sin(th[A[:, i]]))
            if dens == 'odd+': lw += 2 * np.log(np.sin(th[A[:, i]] / 2))
            if dens == 'odd-': lw += 2 * np.log(np.cos(th[A[:, i]] / 2))
        w = np.exp(lw - lw.max()); w /= w.sum()
        I = np.zeros((len(A), h)); I[np.arange(len(A))[:, None], A] = 1
        return I, fixed, w
    if tp == 'S': return [comp(m // 2, 'Sp', [])]
    if m % 2 == 0:
        out = [comp(m // 2, 'even', [])]
        if full_O and m: out.append(comp(m // 2 - 1, 'Sp', [1, -1]))
    else:
        out = [comp(m // 2, 'odd+', [1])]
        if full_O: out.append(comp(m // 2, 'odd-', [-1]))
    return [(I, f, w / len(out)) for I, f, w in out]

def HS(dims, ty, w, x, M, full_O=False):
    h = M // 2; th = 2 * np.pi * (np.arange(h) + .5) / M
    z = np.exp(1j * th)
    # F[a,b] = prod over e^{+-i a}, e^{+-i b}
    F = np.abs((1 - x * np.outer(z, z)) * (1 - x * np.outer(z, z.conj()))) ** 2
    lF = np.log(F)
    g = {s: np.log(np.abs(1 - s * x * z) ** 2) for s in (1, -1)}          # one eigenvalue s against e^{+-ia}
    x2 = x * x
    P = np.log(np.abs((1 - x2 * np.outer(z, z)) * (1 - x2 * np.outer(z, z.conj()))) ** 2)  # pairs a<b in adjoint
    S = np.log(np.abs(1 - x2 * z * z) ** 2)                               # e^{+-2ia}
    g2 = {s: np.log(np.abs(1 - s * x2 * z) ** 2) for s in (1, -1)}
    def ladj(tp, I, f):
        k = I.sum(1)
        # sum over a<b of P[a,b] = (I P I^T diag - sum diag P)/2
        off = (np.einsum('ij,jk,ik->i', I, P, I, optimize=True) - I @ np.diag(P)) / 2
        out = off + k * np.log(1 - x2)
        if tp == 'S': out = out + I @ S + k * 0
        for s in f: out = out + I @ g2[s]
        for i in range(len(f)):
            for j in range(i + 1, len(f)): out = out + np.log(1 - x2 * f[i] * f[j])
        return out
    vec = None
    for i in range(len(dims) - 1, -1, -1):
        comps = node(ty[i], dims[i], M, full_O); new = []
        for I, f, wt in comps:
            if dims[i] == 0: lg = np.zeros(1)
            else:
                lg = ladj(ty[i], I, f)
                if w[i]:
                    lfl = I @ g[1]
                    for s in f: lfl = lfl + np.log(1 - s * x)
                    lg = lg - w[i] * lfl
            val = wt * np.exp(lg)
            if vec is not None:
                acc = np.zeros(len(wt))
                for (I2, f2, v2) in vec:
                    if dims[i] == 0 or dims[i + 1] == 0: acc += v2.sum(); continue
                    R = lF @ I2.T                                        # h x n2
                    base = np.zeros(len(wt))
                    for s in f2: base += I @ g[s]
                    c0 = sum(np.log(1 - x * s * u) for s in f for u in f2)
                    col = np.zeros(I2.shape[0])
                    for s in f: col += I2 @ g[s]
                    B = max(1, int(2e7 // I2.shape[0]))
                    for b in range(0, len(wt), B):
                        acc[b:b + B] += np.exp(-(I[b:b + B] @ R) - col[None, :]) @ v2 * np.exp(-base[b:b + B] - c0)
                val = val * acc
            new.append((I, f, val))
        vec = new
    return sum(v.sum() for _, _, v in vec)

if __name__ == '__main__':
    import hilbert as H
    rng = np.random.default_rng(1)
    for dims, ty, w in [((2,), 'S', (8,)), ((3, 2), 'OS', (3, 2)), ((4, 2, 2), 'OSO', (3, 1, 1)), ((2, 3, 2), 'SOS', (2, 1, 1)), ((4, 5, 2), 'SOS', (3, 0, 2)), ((1, 2, 2, 2, 1), 'OSOSO', (0, 1, 0, 1, 0))]:
        for fo in (False, True):
            a = H.HS(dims, list(ty), w, .35, 60, fo); b = HS(dims, list(ty), w, .35, 60, fo)
            print(dims, ty, w, fo, a, b, abs(a / b - 1) < 1e-12)
