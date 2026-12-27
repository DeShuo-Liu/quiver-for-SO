"""Partitions of so_N and their usual quivers: the chain T_rho[SO(N)] of a special orbit, its cut node and reflected nodes,
the quiver L of the note, and the lower orbit mu."""
from fractions import Fraction


def parts(n, mx=None):
    if n == 0: yield (); return
    for a in range(min(n, mx or n), 0, -1):
        for r in parts(n-a, a): yield (a,)+r


def transpose(la): return tuple(sum(1 for x in la if x > i) for i in range(la[0])) if la else ()
def is_so(la): return all(la.count(a) % 2 == 0 for a in la if a % 2 == 0)
def is_sp(la): return all(la.count(a) % 2 == 0 for a in la if a % 2 == 1)
def very_even(la): return all(x % 2 == 0 for x in la)
def special(la): return is_so(transpose(la)) if sum(la) % 2 else is_sp(transpose(la))


def dominates(a, b):
    s = t = 0
    for i in range(max(len(a), len(b))):
        s += a[i] if i < len(a) else 0
        t += b[i] if i < len(b) else 0
        if t > s: return False
    return True


def collapse(la, ok):
    c = [m for m in parts(sum(la)) if ok(m) and dominates(la, m)]
    return next(m for m in c if all(dominates(m, x) for x in c))


def dual(la):
    """dual partition: of sp_(N-1) for odd N, of so_N for even N"""
    if sum(la) % 2:
        l = tuple(x for x in la[:-1]+(la[-1]-1,) if x)
        return collapse(transpose(collapse(l, is_sp)), is_sp)
    return collapse(transpose(la), is_so)


def chain(la):
    """N-2 balanced nodes, SO(2) first; the box of node k from the right is the multiplicity of k in the dual"""
    L = sum(la)-2
    rho = dual(la)
    f = [rho.count(L-j) for j in range(L)]
    a, b = [Fraction(1)], [Fraction(0)]                 # n_j = a_j n_0 + b_j from the balance of the nodes
    pa = pb = Fraction(0)
    for j in range(L):
        na, nb = 2*a[j]-pa, 2*b[j]+(2 if j % 2 else -2)-f[j]-pb
        pa, pb = a[j], b[j]
        a.append(na); b.append(nb)
    n0 = -b[L]/a[L]
    n = [a[j]*n0+b[j] for j in range(L)]
    assert all(x.denominator == 1 and x >= 0 for x in n)
    return [('C' if j % 2 else 'B' if x % 2 else 'D', int(x)//2, f[j]) for j, x in enumerate(n)]


def show(Q):
    name = {'D': lambda r: 'SO(%d)' % (2*r), 'B': lambda r: 'SO(%d)' % (2*r+1), 'C': lambda r: 'Sp(%d)' % r}
    return ' - '.join(name[t](r)+('[%d]' % f if f else '') for t, r, f in Q)


def reaches_so(Q, j, d):
    """walking from node j in direction d: is an SO(2s) node reached before any box on an Sp node?"""
    c = j+d
    while 0 <= c < len(Q):
        t, r, f = Q[c]
        if t == 'C' and f: return False
        if t == 'D' and r: return True
        c += d
    return False


def cut_nodes(Q):
    return [j for j, (t, r, f) in enumerate(Q) if t == 'D' and r and f and reaches_so(Q, j, 1) and reaches_so(Q, j, -1)]


def reflected_nodes(Q, j):
    out = []
    for c in range(j+1, len(Q)):
        t, r, f = Q[c]
        if t == 'C' and f: break
        if t == 'D' and r: out.append(c)
    return out


def quiver_L(Q, j):
    Q = [list(x) for x in Q]
    Q[j] = ['B', Q[j][1]-1, Q[j][2]-2]
    Q[j-1][2] += 1; Q[j+1][2] += 1
    return [tuple(x) for x in Q]


def lower(la):
    a = la[-1]
    assert a % 2 == 0 and la[-2] == a
    return tuple(x for x in sorted(la[:-2]+(a-1, a-1, 1, 1), reverse=True))


def kraft_procesi(la):
    """pairs of consecutive different parts that are both even, 0 counting as the last part"""
    s = sorted(set(la), reverse=True)+[0]
    return [(x, y) for x, y in zip(s, s[1:]) if x % 2 == 0 and y % 2 == 0]
