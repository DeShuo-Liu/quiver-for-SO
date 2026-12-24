"""Explicit vacuum on every leaf of the two Higgs branches.

For every rank vector r found by higgsing.py:
 1. build vevs X_i : V_{i-1} -> V_i from a nilpotent matrix M of the flavour algebra with rank M^i = r_i,
    V_i = im M^i + (d_i - r_i extra directions on which all fields vanish);
 2. check the F-terms of all nodes, flow along the complexified gauge orbit until the D-terms vanish too;
 3. gauge boson mass matrix: number of massless gauge bosons = dim of the unbroken group;
 4. massless hypers = ker(dF)/(gauge directions): their number and their character under a generic torus
    element of the unbroken group, compared with the residual quiver;
 5. Jordan type of the meson.
Everything is done with the full theory, including all fields that are zero.
"""
import numpy as np, sys
from scipy.linalg import expm, null_space
from higgsing import THEORIES, types, leaves, flavours, leaf_dim, partition, show, dimG
rng = np.random.default_rng(7)

def J(n):
    k = n // 2
    return np.block([[np.zeros((k, k)), np.eye(k)], [-np.eye(k), np.zeros((k, k))]])
def form(t, n):
    return np.eye(n) if t == 'O' else J(n)

def nilpotent(lam, eps):
    """N x N matrix M and form B with B^T = eps B, M^T B + B M = 0, Jordan type lam (complex entries allowed)"""
    N = sum(lam); M = np.zeros((N, N), complex); B = np.zeros((N, N), complex)
    pos = 0; parts = sorted(lam, reverse=True); i = 0
    while i < len(parts):
        p = parts[i]
        # a single block of size p carries a form of sign (-1)^(p-1)
        if (-1) ** (p - 1) == eps:
            for a in range(p - 1): M[pos + a + 1, pos + a] = 1
            for a in range(p): B[pos + a, pos + p - 1 - a] = (-1) ** a
            pos += p; i += 1
        else:  # two blocks paired with each other
            assert parts[i + 1] == p
            q = pos + p
            for a in range(p - 1): M[pos + a + 1, pos + a] = 1; M[q + a + 1, q + a] = 1
            for a in range(p):
                B[pos + a, q + p - 1 - a] = (-1) ** a
                B[q + p - 1 - a, pos + a] = eps * (-1) ** a
            pos += 2 * p; i += 2
    assert np.allclose(B.T, eps * B) and np.allclose(M.T @ B + B @ M, 0) and abs(np.linalg.det(B)) > .5
    return M, B

def standardise(beta, t):
    """S with S^T beta S = standard form; beta pairs every basis vector with exactly one basis vector, so S is unitary"""
    n = beta.shape[0]
    if n == 0: return np.zeros((0, 0), complex)
    partner = [int(np.argmax(abs(beta[a]))) for a in range(n)]
    assert all(np.sum(abs(beta[a]) > 1e-12) == 1 and partner[partner[a]] == a for a in range(n))
    e = np.eye(n, dtype=complex); E, F, O = [], [], []
    for a in range(n):
        b = partner[a]
        if t == 'S':
            if a < b: E.append(e[a]); F.append(e[b] / beta[a, b])
        elif a == b: O.append(e[a] / np.sqrt(beta[a, a] + 0j))
        elif a < b:
            O.append((e[a] + e[b] / beta[a, b]) / np.sqrt(2)); O.append(1j * (e[a] - e[b] / beta[a, b]) / np.sqrt(2))
    S = np.array(O if t == 'O' else E + F).T
    assert np.allclose(S.T @ beta @ S, form(t, n)) and np.allclose(S.conj().T @ S, np.eye(n))
    return S

def algebraic_vacuum(th, r):
    """V_i = im M^i with the form (M^i x, M^i y) = x^T B M^i y; X_i is the restriction of M. Solves the F-terms."""
    N, d = th['N'], th['d']; ty = types(th['first'], len(d))
    t0 = 'S' if ty[0] == 'O' else 'O'; eps = -1 if t0 == 'S' else 1
    M, B = nilpotent(partition(r, N), eps)
    basis = [standardise(B, t0)]
    Mi = np.eye(N, dtype=complex)
    for i, ri in enumerate(r, 1):
        Mi = M @ Mi
        x = np.eye(N, dtype=complex)[:, [a for a in range(N) if np.abs(Mi[:, a]).max() > .5]]   # Jordan basis vectors
        assert x.shape[1] == ri
        basis.append(Mi @ x @ standardise(x.T @ B @ Mi @ x, ty[i - 1]))
    X = []
    for i in range(1, len(d) + 1):
        dp = N if i == 1 else d[i - 2]
        rp = N if i == 1 else r[i - 2]
        full = np.zeros((d[i - 1], dp), complex)
        if r[i - 1]:
            sol = np.linalg.lstsq(basis[i], M @ basis[i - 1], rcond=None)[0]
            assert np.allclose(basis[i] @ sol, M @ basis[i - 1])
            full[np.ix_(idx(ty[i-1], d[i-1], r[i-1]), idx(t0 if i == 1 else ty[i-2], dp, rp))] = sol
        X.append(full)
    return X

def idx(t, d, r):
    """positions of the broken directions inside the standard basis of V_i"""
    if t == 'O': return list(range(r))
    k = r // 2; n = d // 2
    return list(range(k)) + [n + a for a in range(k)]
def cidx(t, d, r):
    s = set(idx(t, d, r)); return [a for a in range(d) if a not in s]

def generators(t, n):
    """orthonormal basis of the compact Lie algebra (antihermitian matrices)"""
    out = []
    if t == 'O':
        for a in range(n):
            for b in range(a):
                m = np.zeros((n, n), complex); m[a, b] = 1; m[b, a] = -1; out.append(m / np.sqrt(2))
        return out
    # usp(n): antihermitian T with T^T J + J T = 0 ; take the null space over the reals
    k = n // 2
    for a in range(k):
        for b in range(a, k):
            for typ in range(4):
                A = np.zeros((k, k), complex); C = np.zeros((k, k), complex)
                if typ == 0:
                    if a == b: continue
                    A[a, b] = 1; A[b, a] = -1
                if typ == 1: A[a, b] = 1j; A[b, a] = 1j
                if typ == 2: C[a, b] = 1; C[b, a] = 1
                if typ == 3: C[a, b] = 1j; C[b, a] = 1j
                m = np.block([[A, C], [-C.conj(), A.conj()]])
                out.append(m / np.sqrt(np.sum(abs(m) ** 2)))
    return out

def run(name, th, verbose=True):
    N, d = th['N'], th['d']; n = len(d); ty = types(th['first'], n); t0 = 'S' if ty[0] == 'O' else 'O'
    D = [N] + list(d); T = [t0] + ty
    B = [form(T[i], D[i]).astype(complex) for i in range(n + 1)]
    Binv = [np.linalg.inv(b) for b in B]
    gens = [None] + [generators(T[i], D[i]) for i in range(1, n + 1)]
    for i in range(1, n + 1):
        assert len(gens[i]) == dimG(T[i], D[i])
        for g in gens[i]: assert np.allclose(g.T @ B[i] + B[i] @ g, 0) and np.allclose(g + g.conj().T, 0)
    dimg = sum(len(g) for g in gens[1:])
    dimR = sum(D[i] * D[i + 1] for i in range(n))
    def F(X):
        """F-term at node i: X_i B^-1 X_i^T  - (adjoint of X_{i+1}) X_{i+1}, as bilinear form on V_i^*"""
        res = []
        for i in range(1, n + 1):
            f = X[i - 1] @ Binv[i - 1] @ X[i - 1].T
            if i < n: f = f - sgn[i] * Binv[i] @ X[i].T @ B[i + 1] @ X[i] @ Binv[i].T
            res.append(f)
        return res
    # sign: fixed once per node by the type (absorbed in a phase of X otherwise)
    sgn = {}
    for i in range(1, n):
        sgn[i] = 1
    out = []
    for r in sorted(leaves(th), key=lambda r: (-leaf_dim(r, N, ty), partition(r, N))):
        W = [a - b for a, b in zip(d, r)]; w = flavours(r, N)
        X = algebraic_vacuum(th, r)
        # fix the phases so that the F-terms hold with the sign convention above
        for i in range(1, n):
            a = X[i - 1] @ Binv[i - 1] @ X[i - 1].T
            b = Binv[i] @ X[i].T @ B[i + 1] @ X[i] @ Binv[i].T
            if np.linalg.norm(b) > 1e-9:
                c = np.vdot(b, a) / np.vdot(b, b)
                X[i] = X[i] * np.sqrt(c + 0j)
                assert np.allclose(a, c * b, atol=1e-6 * (1 + np.linalg.norm(a)))
                assert abs(abs(c) - 1) < 1e-6
        # flow to D = 0
        def Dterm(X):
            res = []
            for i in range(1, n + 1):
                h = X[i - 1] @ X[i - 1].conj().T
                if i < n: h = h - X[i].conj().T @ X[i]
                # projection of the hermitian matrix h to i*Lie(K_i)
                p = sum((np.trace((1j * g).conj().T @ h)) * (1j * g) for g in gens[i]) if gens[i] else 0 * h
                res.append(p)
            return res
        # normalise the size
        eps = .2
        for step in range(200000):
            Dt = Dterm(X); nD = np.sqrt(sum(np.linalg.norm(q) ** 2 for q in Dt)); nX = np.sqrt(sum(np.linalg.norm(x) ** 2 for x in X))
            if nX == 0 or nD < 1e-13 * nX ** 2: break
            s = eps / max(np.linalg.norm(q, 2) + 1e-300 for q in Dt) if step < 20 else .25 / (nX ** 2 / 4 + 1e-300)
            s = min(s, .5 / max(np.linalg.norm(x, 2) ** 2 for x in X))
            g = [np.eye(N)] + [expm(-s * q) for q in Dt]
            ginv = [np.eye(N)] + [expm(s * q) for q in Dt]
            X = [g[i] @ X[i - 1] @ ginv[i - 1] for i in range(1, n + 1)]
        nX = np.sqrt(sum(np.linalg.norm(x) ** 2 for x in X))
        Fn = max(np.abs(f).max() for f in F(X)); Dn = max(np.abs(q).max() for q in Dterm(X))
        # gauge boson masses
        vecs = []
        for i in range(1, n + 1):
            for g in gens[i]:
                dX = [np.zeros_like(x) for x in X]
                dX[i - 1] = g @ X[i - 1]
                if i < n: dX[i] = -X[i] @ g
                vecs.append(np.concatenate([x.ravel() for x in dX]))
        A = np.array(vecs)                                 # dimg x dimR
        m2 = np.real(A.conj() @ A.T); ev = np.linalg.eigvalsh(m2)
        massless_v = int(np.sum(ev < 1e-9))
        gap = ev[ev >= 1e-9].min() if (ev >= 1e-9).any() else None
        dimH = sum(dimG(t, m) for t, m in zip(ty, W))
        # massless hypers: ker dF / gauge directions
        rows = []
        off = np.cumsum([0] + [D[i] * D[i + 1] for i in range(n)])
        E = np.eye(dimR)
        cols = []
        for k in range(dimR):
            dX = []
            for i in range(n): dX.append(E[k, off[i]:off[i + 1]].reshape(D[i + 1], D[i]).astype(complex))
            res = []
            for i in range(1, n + 1):
                f = dX[i - 1] @ Binv[i - 1] @ X[i - 1].T + X[i - 1] @ Binv[i - 1] @ dX[i - 1].T
                if i < n: f = f - Binv[i] @ (dX[i].T @ B[i + 1] @ X[i] + X[i].T @ B[i + 1] @ dX[i]) @ Binv[i].T
                res.append(f.ravel())
            cols.append(np.concatenate(res))
        dF = np.array(cols).T
        K = null_space(dF, rcond=1e-9)
        rkA = np.linalg.matrix_rank(A, tol=1e-6)
        chir = K.shape[1] - rkA                            # massless chirals = 2 x hypers
        # gauge directions lie in the kernel
        assert np.linalg.norm(dF @ A.T) < 1e-6
        # character of the unbroken torus
        th_ = {}
        h = [np.eye(N, dtype=complex)]
        for i in range(1, n + 1):
            m = np.eye(D[i], dtype=complex); ci = cidx(T[i], D[i], r[i - 1]); q = len(ci)
            if T[i] == 'O':
                for a in range(q // 2):
                    ph = rng.uniform(.3, 2.8); c, s = np.cos(ph), np.sin(ph)
                    m[np.ix_([ci[2 * a], ci[2 * a + 1]], [ci[2 * a], ci[2 * a + 1]])] = [[c, -s], [s, c]]
            else:
                k = q // 2
                for a in range(k):
                    ph = rng.uniform(.3, 2.8)
                    m[ci[a], ci[a]] = np.exp(1j * ph); m[ci[k + a], ci[k + a]] = np.exp(-1j * ph)
            assert np.allclose(m.T @ B[i] @ m, B[i])
            h.append(m)
        def act(vec):
            y = []
            for i in range(n):
                x = vec[off[i]:off[i + 1]].reshape(D[i + 1], D[i]); y.append((h[i + 1] @ x @ np.linalg.inv(h[i])).ravel())
            return np.concatenate(y)
        # vacuum invariant
        vac = np.concatenate([x.ravel() for x in X]); assert np.linalg.norm(act(vac) - vac) < 1e-8 * (1 + nX)
        trK = sum(np.vdot(K[:, a], act(K[:, a])) for a in range(K.shape[1]))
        if rkA:
            U, sv, _ = np.linalg.svd(A.T, full_matrices=False); I = U[:, :rkA]
            trI = sum(np.vdot(I[:, a], act(I[:, a])) for a in range(rkA))
        else: trI = 0
        chi = [np.trace(h[i][np.ix_(cidx(T[i], D[i], r[i - 1]), cidx(T[i], D[i], r[i - 1]))]) if i and W[i - 1] else 0 for i in range(n + 1)]
        pred = 2 * leaf_dim(r, N, ty) + sum(w[i - 1] * chi[i] for i in range(1, n + 1)) + sum(chi[i] * chi[i + 1] for i in range(1, n))
        predn = 2 * leaf_dim(r, N, ty) + sum(w[i - 1] * W[i - 1] for i in range(1, n + 1)) + sum(W[i - 1] * W[i] for i in range(1, n))
        # meson
        M = Binv[0] @ X[0].T @ B[1] @ X[0]
        rk = []; P = np.eye(N, dtype=complex); worst = (1., 0.)
        for k in range(1, N + 1):
            P = P @ M / max(np.linalg.norm(M, 2), 1e-30)
            sv = np.linalg.svd(P, compute_uv=False)
            q = r[k - 1] if k <= n else 0
            if q: worst = (min(worst[0], sv[q - 1]), worst[1])
            if q < N: worst = (worst[0], max(worst[1], sv[q]))
            rk.append(int(np.sum(sv > 1e-8)))
        ok = (Fn < 1e-9 and Dn < 1e-9 and massless_v == dimH and chir == predn and abs(trK - trI - pred) < 1e-7
              and tuple(rk[:n]) == tuple(r))
        out.append(ok)
        if verbose:
            print(f'{show(partition(r, N)):12s} |F|={Fn:.0e} |D|={Dn:.0e} |X|^2={nX**2:6.2f}  massless vectors {massless_v:2d} (dim H = {dimH:2d}), lightest m^2 {0 if gap is None else gap:.3f}'
                  f'  massless hypers {chir/2:5.1f} (predicted {predn/2:5.1f}), character ok {abs(trK-trI-pred)<1e-7}, ranks of M^i {tuple(rk[:n])==tuple(r)} (smallest nonzero sv {worst[0]:.0e}, largest zero sv {worst[1]:.0e})  {"OK" if ok else "FAIL"}', flush=True)
    print(name, 'all vacua OK' if all(out) else 'PROBLEM', len(out)); return all(out)

if __name__ == '__main__':
    for name in (sys.argv[1:] or THEORIES):
        run(name, THEORIES[name])
