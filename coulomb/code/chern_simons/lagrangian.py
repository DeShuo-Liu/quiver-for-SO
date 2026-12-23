"""The Lagrangian of the (4^2,1) quiver, sections 10 and 11 of the formula note:

  SO(2) -X1- Sp(1) -X2- SO(4) -X3- Sp(2) -X4- SO(6) -X5- Sp(3)_k ~T~ SO(6)'_{-2k} -Y- Sp(1)'

Everything is tested on random numbers:
  1. the identities of the moment maps, and the superpotential before and after the shifts;
  2. N=3: potential and Yukawa terms at the two nodes with a level are invariant under one SU(2);
  3. N=4 as g -> infinity: potential and Yukawa terms of the whole quiver are invariant under SU(2)_H and SU(2)_C separately;
  4. the vacuum equations for T: their solutions are three blocks (a_i, b_i), up to gauge transformations.
Parts 2 and 3 have control cases that must fail.  Needs numpy, takes about one minute.

Conventions.  A half-hyper between SO(2R) and Sp(r) is a 2R x 2r matrix Z of chiral multiplets with kinetic term tr Z^dagger Z.
Moment maps: M = Z J Z^T at the SO node, N = J Z^T Z at the Sp node.  The real scalar sigma and the adjoint chiral phi of the nodes
act on Z as  sigma_SO Z - Z sigma_Sp  and  phi_SO Z + Z phi_Sp.  So the SU(2) triplet of a node is (sigma, s phi), s = -1 for SO, +1 for Sp.
As g -> infinity the vector multiplets of level 0 only impose constraints: their moment maps vanish, and so do the matching
combinations of the fermions.  Their scalars (sigma, phi) stay arbitrary."""
import numpy as np
rng = np.random.default_rng(5); pi = np.pi; tr = np.trace; norm = np.linalg.norm
SO = {'S1': 2, 'S2': 4, 'S3': 6, "S'": 6}; SP = {'P1': 1, 'P2': 2, 'P3': 3, "P'": 1}      # P3 and S' have the levels k and -2k
EDGE = {'X1': ('S1', 'P1'), 'X2': ('S2', 'P1'), 'X3': ('S2', 'P2'), 'X4': ('S3', 'P2'), 'X5': ('S3', 'P3'), 'T': ("S'", 'P3'), 'Y': ("S'", "P'")}
HYPER = [e for e in EDGE if e != 'T']
LEVEL0 = {'S1': ['X1'], 'P1': ['X1', 'X2'], 'S2': ['X2', 'X3'], 'P2': ['X3', 'X4'], 'S3': ['X4', 'X5'], "P'": ['Y']}
SHIFT = {'S1': [('X1', -1)], 'P1': [('X2', -1), ('X1', 1)], 'S2': [('X3', -1), ('X2', 1)], 'P2': [('X4', -1), ('X3', 1)],
         'S3': [('X5', -1), ('X4', 1)], "P'": [('Y', 1)]}                                 # phi = hat phi + (pi/k) x these moment maps
def J(r): return np.kron(np.array([[0, 1], [-1, 0]]), np.eye(r))
def cx(*s): return rng.normal(size=s) + 1j * rng.normal(size=s)
def dim(a): return SO[a] if a in SO else 2 * SP[a]
def sgn(a): return -1 if a in SO else 1
def shape(e): return dim(EDGE[e][0]), dim(EDGE[e][1])
def Je(e): return J(SP[EDGE[e][1]])
def proj(a, H):
    """projection on the Lie algebra of node a"""
    if a in SO: return (H - H.T) / 2
    j = J(SP[a]); return (H + j @ H.T @ j) / 2
def mc(a, z, w=None):
    """complex moment map at node a: M or N;  with w its first variation"""
    j = J(z.shape[1] // 2); f = (lambda u, v: u @ j @ v.T) if a in SO else (lambda u, v: j @ u.T @ v)
    return f(z, z) if w is None else f(z, w) + f(w, z)
def mr(a, z, w=None): w = z if w is None else w; return proj(a, w @ z.conj().T if a in SO else z.conj().T @ w)
def fields(edges=EDGE, size=0.7): return {e: size * cx(*shape(e)) for e in edges}
def triplets():
    out = {}
    for a in LEVEL0: h = cx(dim(a), dim(a)); out[a] = (proj(a, (h + h.conj().T) / 2), proj(a, cx(dim(a), dim(a))))
    return out

# ---- 1. superpotential:  W0 with Phi, Phi';  W1 after Phi, Phi' are integrated out;  W2 after the shifts
def level0(phi, Z): return sum(tr(phi[a] @ mc(a, Z[e])) for a in LEVEL0 for e in LEVEL0[a]) / 2
def W0(Z, phi, Phi, Phi1, k):
    return level0(phi, Z) + tr(Phi @ (mc('P3', Z['X5']) + mc('P3', Z['T']))) / 2 + tr(Phi1 @ (mc("S'", Z['T']) + mc("S'", Z['Y']))) / 2 \
        - k / (8 * pi) * (tr(Phi @ Phi) - tr(Phi1 @ Phi1))
def W1(Z, phi, k):
    N, M = mc('P3', Z['X5']) + mc('P3', Z['T']), mc("S'", Z['T']) + mc("S'", Z['Y']); return level0(phi, Z) + pi / (2 * k) * (tr(N @ N) - tr(M @ M))
def W2(Z, hat, k):
    return level0(hat, Z) + pi / k * (tr(mc('P3', Z['X5']) @ mc('P3', Z['T'])) - tr(mc("S'", Z['T']) @ mc("S'", Z['Y'])))
def shifted(hat, Z, k):
    """(sigma, phi) from (hat sigma, hat phi);  sigma shifts with the real moment maps"""
    return {a: (hat[a][0] + sgn(a) * pi / k * sum(x * mr(a, Z[e]) for e, x in L), hat[a][1] + pi / k * sum(x * mc(a, Z[e]) for e, x in L)) for a, L in SHIFT.items()}
def all_scalars(Z, free, k, c=1.0, ratio=1.0):
    """add (sigma, phi) of the two nodes with a level.  c = 1 is the superpotential above;  the second level is -2k / ratio"""
    out = dict(free); g = 2 * pi / k
    out['P3'] = (g * (mr('P3', Z['X5']) + mr('P3', Z['T'])), c * g * (mc('P3', Z['X5']) + mc('P3', Z['T'])))
    out["S'"] = (ratio * g * (mr("S'", Z['T']) + mr("S'", Z['Y'])), -c * ratio * g * (mc("S'", Z['T']) + mc("S'", Z['Y'])))
    return out

# ---- 2. and 3. scalar potential and Yukawa terms
def F(Z, s, e): a, b = EDGE[e]; return s[a][1] @ Z[e] + Z[e] @ s[b][1]                    # F-term of Z, up to a factor J
def D(Z, s, e): a, b = EDGE[e]; return s[a][0] @ Z[e] - Z[e] @ s[b][0]
def potential(Z, s): return sum(norm(F(Z, s, e)) ** 2 + norm(D(Z, s, e)) ** 2 for e in EDGE)
def yukawa(Z, psi, s, k, c=1.0, ratio=1.0):
    """quadratic form of the fermions psi of the edges, with the gaugini of the two nodes with a level integrated out"""
    q = 0
    for e, (a, b) in EDGE.items():
        p = psi[e]; q -= tr(p.conj().T @ (s[a][0] @ p - p @ s[b][0])).real + (tr(s[a][1] @ mc(a, p)) + tr(s[b][1] @ mc(b, p))).real
    N1, M1 = mc('P3', Z['X5'], psi['X5']) + mc('P3', Z['T'], psi['T']), mc("S'", Z['T'], psi['T']) + mc("S'", Z['Y'], psi['Y'])
    q -= c * pi / k * (tr(N1 @ N1) - ratio * tr(M1 @ M1)).real
    return q + 4 * pi / k * (norm(mr('P3', Z['X5'], psi['X5']) + mr('P3', Z['T'], psi['T'])) ** 2 - ratio * norm(mr("S'", Z['T'], psi['T']) + mr("S'", Z['Y'], psi['Y'])) ** 2)
def su2(): v = cx(2); return v / norm(v)
def turn(z, al, be): return al * z + be * z.conj() @ J(z.shape[1] // 2)                    # scalars;  fermions turn with (al*, -be*)
def turn_triplet(a, t, al, be):
    s, f = t[0], sgn(a) * t[1]
    return (abs(al) ** 2 - abs(be) ** 2) * s - al * np.conj(be) * f - np.conj(al) * be * f.conj().T, sgn(a) * (al ** 2 * f + 2 * al * be * s - be ** 2 * f.conj().T)

def constraints(Z, psi=None):
    """moment maps of the six nodes of level 0 (all three components), or their variation along psi, as one real vector"""
    v = []
    for a, L in LEVEL0.items():
        r, f = (sum(m(a, Z[e], *(() if psi is None else (psi[e],))) for e in L) for m in (mr, mc)); v += [r.real, r.imag, f.real, f.imag]
    return np.concatenate([x.ravel() for x in v])
def pack(Z, L): return np.concatenate([np.concatenate([Z[e].real.ravel(), Z[e].imag.ravel()]) for e in L])
def unpack(v, L):
    Z = {}; i = 0
    for e in L: n = shape(e); m = n[0] * n[1]; Z[e] = (v[i:i + m] + 1j * v[i + m:i + 2 * m]).reshape(n); i += 2 * m
    return Z
def columns(f, n): return np.array([f(d) for d in np.eye(n)]).T
def solution():
    """random values of the X and of Y with vanishing moment maps at the nodes of level 0 (Gauss-Newton)"""
    while True:
        v = pack(fields(HYPER, 1.0), HYPER)
        for _ in range(60):
            f = constraints(unpack(v, HYPER))
            if norm(f) < 1e-13: break
            jac = columns(lambda d: (constraints(unpack(v + 1e-6 * d, HYPER)) - constraints(unpack(v - 1e-6 * d, HYPER))) / 2e-6, len(v)); v = v - np.linalg.lstsq(jac, f, rcond=1e-9)[0]
        if norm(f) < 1e-12 and norm(v) > 1: return unpack(v, HYPER)
def fermions(Z):
    """basis of the fermions allowed by the gaugini of the nodes of level 0"""
    L = list(EDGE); C = columns(lambda d: constraints(Z, unpack(d, L)), len(pack(Z, L))); _, s, vt = np.linalg.svd(C); return vt[(s > 1e-9).sum():]

def test3(c, k=2.0, trials=5):
    """nodes of level 0 switched off, one SU(2) on all fields: largest relative change of the potential and of the Yukawa terms"""
    zero = {a: (np.zeros((dim(a),) * 2),) * 2 for a in LEVEL0}; dv = dy = 0
    for _ in range(trials):
        Z, psi, (al, be) = fields(), fields(), su2(); Zt = {e: turn(Z[e], al, be) for e in Z}; pt = {e: turn(psi[e], np.conj(al), -np.conj(be)) for e in Z}
        s, st = all_scalars(Z, zero, k, c), all_scalars(Zt, zero, k, c); dv = max(dv, abs(potential(Zt, st) / potential(Z, s) - 1)); dy = max(dy, abs(yukawa(Zt, pt, st, k, c) / yukawa(Z, psi, s, k, c) - 1))
    return dv, dy
def test4(group, k=2.0, ratio=1.0, solve=True, shift=True, twisted=True, trials=3):
    """SU(2)_H turns the scalars of the X, Y and the fermions of T;  SU(2)_C turns the scalars of T, (hat sigma, hat phi) and the fermions of the X, Y"""
    dv = dy = 0
    for _ in range(trials):
        Z = solution() if solve else fields(HYPER); Z['T'] = 0.7 * cx(6, 6); hat = triplets(); al, be = su2(); Zt, hatt = dict(Z), dict(hat)
        H = HYPER if twisted else list(EDGE); scal, ferm = (H, [e for e in EDGE if e not in H]) if group == 'H' else ([e for e in EDGE if e not in H], H)
        Zt.update({e: turn(Z[e], al, be) for e in scal})
        if group == 'C': hatt = {a: turn_triplet(a, hat[a], al, be) for a in hat}
        s, st = (all_scalars(z, shifted(h, z, k) if shift else h, k, 1.0, ratio) for z, h in ((Z, hat), (Zt, hatt)))
        dv = max(dv, abs(potential(Zt, st) / potential(Z, s) - 1)); B = fermions(Z)
        for _ in range(3):
            psi = unpack(rng.normal(size=len(B)) @ B, list(EDGE)); pt = dict(psi); pt.update({e: turn(psi[e], np.conj(al), -np.conj(be)) for e in ferm})
            dy = max(dy, abs(yukawa(Zt, pt, st, k, 1.0, ratio) / yukawa(Z, psi, s, k, 1.0, ratio) - 1))
    return dv, dy

# ---- 4. the D-term equation  sigma' T = T sigma
def dterm(T): return mr("S'", T) @ T - T @ mr('P3', T)
def dterm_variation(T, d):
    h = d @ T.conj().T; g = d.conj().T @ T
    return mr("S'", T) @ d + proj("S'", h + h.conj().T) @ T - d @ mr('P3', T) - T @ proj('P3', g + g.conj().T)
def vacuum():
    """random solution with |T| = 6 (Levenberg-Marquardt), and the number of its zero modes"""
    flat = lambda A: np.concatenate([A.real.ravel(), A.imag.ravel()]); mat = lambda v: (v[:36] + 1j * v[36:]).reshape(6, 6)
    f = lambda v: np.append(flat(dterm(mat(v))), 3 * (v @ v - 36)); v = flat(cx(6, 6)); lam = 1.0
    for _ in range(3000):
        r = f(v); A = np.vstack([columns(lambda d: flat(dterm_variation(mat(v), mat(d))), 72), 6 * v])
        if norm(r) < 1e-12: break
        while True:
            w = v - np.linalg.solve(A.T @ A + lam * np.eye(72), A.T @ r)
            if norm(f(w)) < norm(r) or lam > 1e12: break
            lam *= 4
        v = w; lam /= 3
    s = np.linalg.svd(A[:72], compute_uv=False); return mat(v), norm(r), (s < 1e-6 * s[0]).sum()

if __name__ == '__main__':
    k = 2.0; Z = fields(); hat = triplets(); phi = {a: t[1] for a, t in shifted(hat, Z, k).items()}; hatphi = {a: t[1] for a, t in hat.items()}
    N, M = mc('P3', Z['X5']) + mc('P3', Z['T']), mc("S'", Z['T']) + mc("S'", Z['Y']); rel = lambda x, y: abs(x - y) / abs(y); good, bad = [], []
    def line(text, x): good.append(x); print('   %-43s %.0e' % (text, x))
    print('1. Superpotential, random fields (relative errors)')
    line('tr M^2 = tr N^2 on every edge', max(rel(tr(mc(a, Z[e]) @ mc(a, Z[e])), tr(mc(b, Z[e]) @ mc(b, Z[e]))) for e, (a, b) in EDGE.items()))
    line('M Z = Z N on every edge', max(norm(mc(a, Z[e]) @ Z[e] - Z[e] @ mc(b, Z[e])) / norm(Z[e]) ** 3 for e, (a, b) in EDGE.items()))
    line("W with Phi, Phi' integrated out", rel(W0(Z, phi, 2 * pi / k * N, -2 * pi / k * M, k), W1(Z, phi, k)))
    line('W before and after the shifts', rel(W2(Z, hatphi, k), W1(Z, phi, k)))
    s = all_scalars(Z, shifted(hat, Z, k), k); d = fields(); h = 1e-4; num = lambda t: W1({e: Z[e] + t * d[e] for e in Z}, phi, k)
    line('F-terms used below = derivative of W', rel((8 * (num(h) - num(-h)) - (num(2 * h) - num(-2 * h))) / (12 * h), sum(tr(F(Z, s, e) @ Je(e) @ d[e].T) for e in Z)))
    X = solution(); N5, MY = mc('P3', X['X5']), mc("S'", X['Y'])
    line('level-0 moment maps zero: N_5^6 = 0', norm(np.linalg.matrix_power(N5, 6)) / norm(N5) ** 6); line('                          M_Y^2 = 0', norm(MY @ MY) / norm(MY) ** 2)
    print('2. N=3 at the two nodes with a level: relative change under one SU(2)          potential   Yukawa')
    for c, name in ((1.0, 'coefficients of the note'), (0.5, 'control: quartic superpotential x 1/2'), (2.0, 'control: quartic superpotential x 2')):
        x = test3(c); (good if c == 1 else bad).extend(x); print('   %-74s %.0e      %.0e' % ((name,) + x))
    print('3. N=4 of the whole quiver, g = infinity: relative change                      potential   Yukawa')
    for name, kw in (('k = 2', {}), ('k = 1', dict(k=1.0)), ('k = 3', dict(k=3.0)), ('control: T an ordinary half-hyper', dict(twisted=False)), ('control: levels k and -4k', dict(ratio=0.5)),
                     ('control: phi, sigma not shifted', dict(shift=False)), ('control: level-0 moment maps not zero', dict(solve=False))):
        for g in 'HC': x = test4(g, **kw); (bad if 'control' in name else good).extend(x); print('   %-60s SU(2)_%s      %.0e      %.0e' % ((name, g) + x), flush=True)
    print('4. Vacuum equations at X = Y = 0, in units of |T|^3')
    def parts(T): Z = {e: 0 * z for e, z in fields().items()}; Z['T'] = T; s = all_scalars(Z, {a: (0 * t[0], 0 * t[1]) for a, t in triplets().items()}, k); return norm(F(Z, s, 'T')) / norm(T) ** 3, norm(D(Z, s, 'T')) / norm(T) ** 3
    x = parts(cx(6, 6)); good.append(x[0]); bad.append(x[1]); print('   random T:                F-term %.0e, D-term %.0e' % x)
    T = np.zeros((6, 6), complex); a, b = cx(3), cx(3)
    for i in range(3): T[2 * i:2 * i + 2, i] = a[i] * np.array([1, 1j]); T[2 * i:2 * i + 2, i + 3] = b[i] * np.array([1, -1j])
    x = parts(T); good.extend(x); print('   three blocks (a_i, b_i): F-term %.0e, D-term %.0e' % x)
    ev = [np.sort_complex(np.linalg.eigvals(mc(n, T))) for n in ('P3', "S'")]; x = norm(ev[0] - ev[1]) / norm(ev[0]); good.append(x); print('   N_T and M_T have the same eigenvalues: %.0e' % x)
    V = [vacuum() for _ in range(8)]; x = max(norm(n @ n.conj().T - n.conj().T @ n) / norm(n) ** 2 for n in (mc('P3', T) for T, _, _ in V)); good.append(x)
    print('   8 random solutions: N_T is a normal matrix up to %.0e; zero modes %s, expected 12 + 36 - 3 - 3 = 42 for three blocks' % (x, sorted({int(z) for _, _, z in V})))
    print('identities and symmetries: largest error %.0e;  controls: smallest violation %.0e;  %s' % (max(good), min(bad), 'as expected' if max(good) < 1e-9 and min(bad) > 1e-4 and {z for _, _, z in V} == {42} else 'NOT as expected'))
