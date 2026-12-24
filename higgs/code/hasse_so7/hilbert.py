"""Hilbert series of Higgs branches of chains of SO/O and Sp nodes by the Molien-Weyl integral.

H(t) = int prod_i dg_i  prod_i det_adj(1 - t^2 g_i) / [ prod_i det(1 - t g_i)^{w_i}  prod_i det(1 - t g_i x g_{i+1}) ]
(half-hypers in the fundamental and bifundamental, F-terms a complete intersection).
The integral over the maximal tori is done with the trapezoidal rule, which converges exponentially;
the chain is summed node by node. O(m) nodes are averaged over both components.
"""
import numpy as np
from itertools import combinations
from math import comb

def grid(kind, k, M):
    """Weyl representatives of the torus grid: angles 0<th_1<..<th_k<pi, half-shifted. kind in Sp, SOeven, SOodd, Ominus...
    returns eigenvalue angles list (k angles) and normalised weights"""
    th = np.pi * 2 * (np.arange(M // 2) + .5) / M
    if k == 0: return np.zeros((1, 0))
    return th[np.array(list(combinations(range(M // 2), k)), dtype=int)]

def density(T, kind):
    """|Weyl denominator|^2 up to normalisation, for the compact group"""
    k = T.shape[1]; w = np.ones(T.shape[0]); c = 2 * np.cos(T)
    for i in range(k):
        for j in range(i + 1, k): w = w * (c[:, i] - c[:, j]) ** 2
    if kind == 'Sp':
        for i in range(k): w = w * np.sin(T[:, i]) ** 2
    if kind == 'SOodd':
        for i in range(k): w = w * np.sin(T[:, i] / 2) ** 2
    return w

def node_points(t, m, M, full_O):
    """list of (eigenvalue array [npts, m], weights) for node type t and dimension m. full_O: O(m) instead of SO(m)."""
    if t == 'S':
        k = m // 2; T = grid('Sp', k, M); w = density(T, 'Sp')
        ev = np.concatenate([np.exp(1j * T), np.exp(-1j * T)], axis=1)
        return ev, w / w.sum()
    comps = []
    if m % 2 == 0:
        k = m // 2; T = grid('', k, M); w = density(T, 'SOeven')
        comps.append((np.concatenate([np.exp(1j * T), np.exp(-1j * T)], axis=1), w / w.sum()))
        if full_O and m:
            T = grid('', k - 1, M); w = density(T, 'Sp'); o = np.ones((T.shape[0], 1), complex)
            comps.append((np.concatenate([o, -o, np.exp(1j * T), np.exp(-1j * T)], axis=1), w / w.sum()))
    else:
        k = m // 2; T = grid('', k, M); w = density(T, 'SOodd'); o = np.ones((T.shape[0], 1), complex)
        ev = np.concatenate([o, np.exp(1j * T), np.exp(-1j * T)], axis=1)
        comps.append((ev, w / w.sum()))
        if full_O: comps.append((-ev, w / w.sum()))
    ev = np.concatenate([c[0] for c in comps]); w = np.concatenate([c[1] for c in comps]) / len(comps)
    return ev, w

def fterm(ev, t, x):
    """det over adjoint of (1 - x^2 g): Lambda^2 for O, S^2 for Sp"""
    m = ev.shape[1]; out = np.ones(ev.shape[0], complex)
    for a in range(m):
        for b in range(a + (1 if t == 'O' else 0), m):
            out *= 1 - x * x * ev[:, a] * ev[:, b]
    return out

def HS(dims, ty, w, x, M, full_O=False):
    """Higgs branch Hilbert series at t = x. dims, ty, w listed from the flavour end."""
    n = len(dims)
    if any(d == 0 and f for d, f in zip(dims, w)): pass
    vec = None; prev = None
    for i in range(n - 1, -1, -1):
        ev, wt = node_points(ty[i], dims[i], M, full_O)
        f = wt * fterm(ev, ty[i], x) if dims[i] else wt.astype(complex)
        if w[i] and dims[i]: f = f / np.prod(1 - x * ev, axis=1) ** w[i]
        if vec is not None and prev.shape[1] and ev.shape[1]:
            # sum over the previous node; prev eigenvalues enter through its characteristic polynomial
            acc = np.zeros(ev.shape[0], complex); B = max(1, int(6e6 // max(1, prev.shape[0])))
            for s in range(0, ev.shape[0], B):
                e = ev[s:s + B]; p = np.ones((e.shape[0], prev.shape[0]), complex)
                # det(1 - x g x h) = prod_{a,b} (1 - x e_a h_b); pair h_b with its inverse to stay real where possible
                for a in range(e.shape[1]):
                    q = np.ones((e.shape[0], prev.shape[0]), complex)
                    for b in range(prev.shape[1]): q *= 1 - x * e[:, a:a + 1] * prev[None, :, b]
                    p *= q
                acc[s:s + B] = (vec[None, :] / p).sum(axis=1)
            f = f * acc
        elif vec is not None:
            f = f * vec.sum()
        vec, prev = f, ev
    r = vec.sum()
    assert abs(r.imag) < 1e-9 * abs(r)
    return r.real

# ---------- closed forms
def HA(k):   # C^2/Z_{k+1}
    return lambda t: (1 - t ** (2 * k + 2)) / ((1 - t ** 2) * (1 - t ** (k + 1)) ** 2)
def HD(k):   # C^2/binary dihedral of order 4(k-2)
    return lambda t: (1 + t ** (2 * k - 2)) / ((1 - t ** 4) * (1 - t ** (2 * k - 4)))
def Hc(n):   # C^{2n}/Z_2
    return lambda t: ((1 - t) ** (-2 * n) + (1 + t) ** (-2 * n)) / 2
def dimso_ktheta(N, k):
    """dimension of the irrep of so(N) with highest weight k*theta (theta = e1+e2)"""
    r = N // 2
    if N % 2: rho = [r - i - .5 for i in range(r)]
    else: rho = [r - 1 - i for i in range(r)]
    lam = [k, k] + [0] * (r - 2); num = den = 1.
    l = [a + b for a, b in zip(lam, rho)]
    for i in range(r):
        for j in range(i + 1, r):
            num *= (l[i] ** 2 - l[j] ** 2); den *= (rho[i] ** 2 - rho[j] ** 2)
        if N % 2: num *= l[i]; den *= rho[i]
    return round(num / den)
def Hmin_so(N):
    return lambda t: sum(dimso_ktheta(N, k) * t ** (2 * k) for k in range(0, 400))
def H2A(k):
    return lambda t: 2 * HA(k)(t) - 1

if __name__ == '__main__':
    # quick sanity tests
    x = .4
    print('Sp(1)[8]  ', HS((2,), ['S'], (8,), x, 160), Hmin_so(8)(x))
    print('Sp(1)[5]  ', HS((2,), ['S'], (5,), x, 160), Hmin_so(5)(x), Hc(2)(x))
    print('Sp(1)[4]  ', HS((2,), ['S'], (4,), x, 160), H2A(1)(x))
    print('O(1)[4]   ', HS((1,), ['O'], (4,), x, 160, True), Hc(2)(x))
