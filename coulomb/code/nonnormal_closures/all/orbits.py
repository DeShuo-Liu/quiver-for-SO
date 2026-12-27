"""Functions on nilpotent orbits of so_N and sp_n and on their closures, as graded representations.  No Coulomb branch is used here.

Types: 'B' = so_(2n+1), 'C' = sp_n, 'D' = so_(2n).  A series is a list over the degree k (power q^k, q = t^2) of {2(weight+rho): multiplicity}.
  normal(ty,n,la,K)     functions on the orbit, that is on the normalisation of its closure (Borel-Weil-Bott on G x_P n_2)
  odd(ty,n,mu,J,K)      odd functions on the double cover y_J -> -y_J of the orbit, y_J^2 = prod_(j in J) det <v, X^j w> on the h = -j spaces
  closure(ty,n,la,K)    functions on the closure itself, from the quotient of Kraft and Procesi; for very even la the union of the two orbits
  steps(ty,la)          the steps (x,x,y,y) -> (x-1,x-1,y+1,y+1) with x > y consecutive different parts, both even for so (y = 0 allowed), both odd for sp:
                        list of (x, y, mu, J).  Kraft-Procesi: la not very even has a non-normal closure exactly if there is such a step
"""
from collections import defaultdict
from functools import lru_cache


# --- roots, Weyl dimensions, Bott ---------------------------------------------------------------------------------------------------------------
def roots(ty, n):
    R = []
    for i in range(n):
        for j in range(i+1, n):
            for s in (1, -1):
                v = [0]*n; v[i] = 1; v[j] = s; R.append(tuple(v))
        if ty in 'BC':
            v = [0]*n; v[i] = 1 if ty == 'B' else 2; R.append(tuple(v))
    return R


def rho2(ty, n): return tuple({'B': 2*(n-i)-1, 'C': 2*(n-i), 'D': 2*(n-i-1)}[ty] for i in range(n))


@lru_cache(None)
def dim(ty, n, v):
    num = den = 1; r2 = rho2(ty, n)
    for a in roots(ty, n):
        num *= sum(x*y for x, y in zip(a, v)); den *= sum(x*y for x, y in zip(a, r2))
    assert num % den == 0
    return num//den


def dims(ty, n, ser): return [sum(c*dim(ty, n, v) for v, c in d.items()) for d in ser]


def bott(ty, mu2):
    n = len(mu2); v = [abs(x) for x in mu2]
    if len(set(v)) < n or (ty in 'BC' and 0 in v): return 0, None
    neg = sum(1 for x in mu2 if x < 0) % 2
    s = -1 if (ty in 'BC' and neg) else 1
    if sum(1 for i in range(n) for j in range(i+1, n) if v[i] < v[j]) % 2: s = -s
    v.sort(reverse=True)
    if ty == 'D' and neg: v[-1] = -v[-1]
    return s, tuple(v)


def h_vector(la, n): return sorted((k for p in la for k in range(p-1, -p, -2)), reverse=True)[:n]


def induced(ty, n, la, K, omega=None, shift=0, other=False):
    """sum_k q^(k+shift) H^0(G/P, Sym^k(n_2^*) x omega); other = True: the second orbit of a very even partition"""
    h = h_vector(la, n)
    if other: h = h[:-1]+[-h[-1]]
    n2 = [tuple(s*x for x in a) for a in roots(ty, n) for s in (1, -1) if s*sum(x*y for x, y in zip(a, h)) >= 2]
    P = [defaultdict(int) for _ in range(K+1)]
    if shift <= K: P[shift][omega or (0,)*n] = 1
    for a in n2:
        for k in range(shift+1, K+1):
            for w, c in P[k-1].items(): P[k][tuple(x+y for x, y in zip(w, a))] += c
    r2 = rho2(ty, n); out = []
    for k in range(K+1):
        d = defaultdict(int)
        for w, c in P[k].items():
            s, v = bott(ty, tuple(2*x+y for x, y in zip(w, r2)))
            if s: d[v] += s*c
        d = {v: c for v, c in d.items() if c}
        assert all(c > 0 for c in d.values())
        out.append(d)
    return out


def normal(ty, n, la, K, other=False): return induced(ty, n, la, K, other=other)


def odd(ty, n, mu, J, K):
    h = h_vector(mu, n); om = [0]*n; deg = 0
    for j in J:
        deg += j*sum(1 for p in mu if p > j and (p-j) % 2)
        for i in range(n): om[i] += h[i] == j
    assert deg % 2 == 0
    return induced(ty, n, mu, K, tuple(om), deg//2)


def add(*terms):
    """linear combination of series, [(coefficient, series), ...]"""
    out = []
    for k in range(min(len(s) for _, s in terms)):
        d = defaultdict(int)
        for c, s in terms:
            for v, m in s[k].items(): d[v] += c*m
        out.append({v: m for v, m in d.items() if m})
    return out


# --- partitions ---------------------------------------------------------------------------------------------------------------------------------
def parts(n, mx=None):
    if n == 0: yield (); return
    for a in range(min(n, mx or n), 0, -1):
        for r in parts(n-a, a): yield (a,)+r


def transpose(la): return tuple(sum(1 for x in la if x > i) for i in range(la[0])) if la else ()
def is_so(la): return all(la.count(a) % 2 == 0 for a in la if a % 2 == 0)
def is_sp(la): return all(la.count(a) % 2 == 0 for a in la if a % 2 == 1)
def allowed(ty, la): return is_sp(la) if ty == 'C' else is_so(la)
def special(ty, la): return is_so(transpose(la)) if ty == 'B' else is_sp(transpose(la))
def very_even(ty, la): return ty == 'D' and all(x % 2 == 0 for x in la)


def steps(ty, la):
    e = 1 if ty == 'C' else 0; s = sorted(set(la), reverse=True)+([0] if e == 0 else []); out = []
    for x, y in zip(s, s[1:]):
        if x % 2 == e and y % 2 == e:
            l = list(la)+[0, 0]; i = max(k for k in range(len(l)) if l[k] == x); j = min(k for k in range(len(l)) if l[k] == y)
            l[i] -= 1; l[i-1] -= 1; l[j] += 1; l[j+1] += 1
            mu = tuple(p for p in sorted(l, reverse=True) if p); up = [p for p in la if p > x and p % 2 != e]
            J = {y} if y else set()                              # the sign on the parts x-1 and y+1 of mu
            if up: J ^= {min(up)-1}
            red = set()                                          # square-free representative: det <v,X^j w> with j = p+1, p the next part of mu below
            for k in J:
                q = [p for p in mu if p < k and p % 2 != e]
                if q: red ^= {max(q)+1}
                elif ty == 'C': red ^= {1}
            out.append((x, y, mu, tuple(sorted(red))))
    return out


# --- the closure from the Kraft-Procesi quotient ------------------------------------------------------------------------------------------------
# Remove the first column of la:  C[closure la] = (C[Hom(V0,V1)] x_(g1) C[closure la'])^(G1), a complete intersection.  With universal characters
# prod 1/(1-t x y) prod (1-t^2 x x') = sum_mu t^|mu| s_mu(x) [mu]_(G0)(y), so the multiplicity of [mu]_(G0) in degree d is
# sum_nu (V_mu of GL(N1) : [nu]_(G1)) (multiplicity of [nu] in degree d-|mu|/2 of C[closure la']), and King's rules bring [mu] to standard form.
@lru_cache(None)
def skew(mu, de):
    """Littlewood-Richardson coefficients of s_(mu/de)"""
    if len(de) > len(mu) or any(d > m for d, m in zip(de, mu)): return {}
    C = [(i, j) for i in range(len(mu)) for j in range(mu[i]-1, (de[i] if i < len(de) else 0)-1, -1)]
    out = defaultdict(int); T = {}

    def rec(k, cnt):
        if k == len(C): out[tuple(x for x in cnt if x)] += 1; return
        i, j = C[k]
        for a in range(T.get((i-1, j), -1)+1, min(T.get((i, j+1), len(cnt)), len(cnt)-1)+1):
            if a == 0 or cnt[a-1] > cnt[a]:
                cnt[a] += 1; T[i, j] = a; rec(k+1, cnt); del T[i, j]; cnt[a] -= 1
    rec(0, [0]*(len(C) or 1))
    return dict(out)


@lru_cache(None)
def up_to(n): return [p for k in range(n+1) for p in parts(k)]


@lru_cache(None)
def deltas(ty, n):
    P = [tuple(2*x for x in p) for p in parts(n//2)] if n % 2 == 0 else []
    return P if ty == 'O' else [transpose(p) for p in P]


def associate(N, nu):
    t = list(transpose(nu)) or [0]; t[0] = N-t[0]
    return transpose(tuple(x for x in t if x))


@lru_cache(None)
def modify(ty, N, nu):
    """universal character [nu] of O(N) (ty 'O') or Sp(N) (ty 'S') as (sign, standard label), or (0, None)"""
    sg = 1; star = False
    while True:
        p = len(nu)
        if ty == 'O':
            if p+sum(1 for x in nu if x > 1) <= N: return sg, (associate(N, nu) if star else nu)
            h = 2*p-N
        else:
            if 2*p <= N: return sg, nu
            h = 2*p-N-2
            if h == 0: return 0, None
        be = [nu[i]+p-1-i for i in range(p)]
        if h not in be: return 0, None
        c = h-(p-1-be.index(h))
        be = sorted([b for b in be if b != h]+[0], reverse=True)
        nu = tuple(x for x in (be[k]-(p-1-k) for k in range(p)) if x)
        sg *= (-1)**(c-1) if ty == 'O' else (-1)**c
        star = not star


@lru_cache(None)
def branch(ty, N, mu):
    out = defaultdict(int)
    for k in range(0, sum(mu)+1, 2):
        for de in deltas(ty, k):
            for nu, c in skew(mu, de).items():
                s, l = modify(ty, N, nu)
                if s: out[l] += s*c
    return {l: c for l, c in out.items() if c}


@lru_cache(None)
def ring(ty, la, K):
    N = sum(la); lp = tuple(x-1 for x in la if x > 1); N1 = sum(lp)
    if not lp: return [{(): 1}]+[{} for _ in range(K)]
    t1 = 'S' if ty == 'O' else 'O'; inner = ring(t1, lp, K); out = [defaultdict(int) for _ in range(K+1)]
    for mu in up_to(2*K):
        m = sum(mu)
        if m % 2 or len(mu) > N1: continue
        s, l = modify(ty, N, mu)
        if not s: continue
        b = branch(t1, N1, mu)
        for e in range(K-m//2+1):
            c = sum(x*inner[e].get(nu, 0) for nu, x in b.items())
            if c: out[e+m//2][l] += s*c
    out = [{l: c for l, c in d.items() if c} for d in out]
    assert all(c > 0 for d in out for c in d.values())
    return out


def closure(ty, n, la, K):
    N = sum(la); r = rho2(ty, n); out = []
    for d in ring('S' if ty == 'C' else 'O', la, K):
        o = defaultdict(int)
        for l, c in d.items():
            if 2*len(l) > N: l = associate(N, l)
            v = list(l)+[0]*(n-len(l)); o[tuple(2*x+y for x, y in zip(v, r))] += c
            if ty == 'D' and v[-1]: v[-1] *= -1; o[tuple(2*x+y for x, y in zip(v, r))] += c
        out.append(dict(o))
    return out
