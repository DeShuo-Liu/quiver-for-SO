"""Write the two Hasse diagrams and the table of steps as LaTeX, directly from the output of higgsing.py and slices.py."""
import sys
from higgsing import *
from slices import classify
from kp import special

NICE = {'D3': 'A3', 'b2': 'c2', 'c1': 'A1'}               # equal singularities, one name each

def tex_part(lam):
    out = []
    for p in sorted(set(lam), reverse=True):
        m = lam.count(p); out.append(str(p) + (f'^{m}' if m > 1 else ''))
    return '(' + ','.join(out) + ')'

def tex_slice(nm):
    nm = NICE.get(nm, nm)
    if nm.startswith('2A'): return '2A_{%s}' % nm[2:]
    return '%s_{%s}' % (nm[0], nm[1:])

def tex_group(t, m):
    return r'\SO(%d)' % m if t == 'O' else r'\Sp(%d)' % (m // 2)

def quiver_tex(W, w, ty, x0, y, s):
    """nodes keep the column they have in the full quiver; x0 = position of the far end (node n), s = spacing"""
    n = len(W); out = []
    pos = {i: x0 + s * (n - 1 - i) for i in range(n)}
    live = [i for i in range(n) if W[i] > (1 if ty[i] == 'O' else 0)]
    if not live: return None
    assert live == list(range(min(live), max(live) + 1))
    assert all(w[i] == 0 for i in range(n) if i not in live)
    out.append(r'\draw (%.2f,%.2f)--(%.2f,%.2f);' % (pos[max(live)], y, pos[min(live)], y))
    for i in live:
        out.append(r'\nd{%.2f}{%.2f}{%s}' % (pos[i], y, tex_group(ty[i], W[i])))
        if w[i]: out.append(r'\bx{%.2f}{%.2f}{%d}' % (pos[i], y, w[i]))
    return '\n'.join(out)

LAYOUT = {   # row and horizontal position of every leaf
 'so7': dict(dx=1.3, h=1.22, s=.88, left=-3.3, right=3.3, inside=[], rows=[
    ['6'], ['42'], ['411', '33'], ['222'], ['2211'], ['21111'], ['111111']]),
}

def data(name):
    th = THEORIES[name]; ty = types(th['first'], len(th['d'])); N = th['N']
    L = {partition(r, N): r for r in leaves(th)}
    E = []
    for lam, r in L.items():
        st, w, W = minimal_steps(r, th)
        for v in st:
            r2 = tuple(a + b for a, b in zip(r, v))
            E.append((lam, partition(r2, N), v, w, classify(v, w, ty)[0]))
    return th, ty, N, L, E

def figure(name):
    th, ty, N, L, E = data(name); lay = LAYOUT[name]; out = []
    pos, part = {}, {}
    for j, row in enumerate(lay['rows']):
        y = -lay['h'] * j
        xs = {1: [0], 2: [-lay['dx'], lay['dx']], 3: [-lay['dx'], 0, lay['dx']]}[len(row)]
        for x, key in zip(xs, row):
            pos[key] = (x, y); part[key] = tuple(int(c) for c in key.rstrip('I'))
    assert set(part.values()) == set(L)
    n = len(th['d']); s = lay['s']; width = s * (n - 1)
    # lines with slices
    nlines = 0
    for a, b, v, w, nm in E:
        ka = [k for k in pos if part[k] == a]; kb = [k for k in pos if part[k] == b]
        if nm.startswith('2A') and len(kb) == 2: nm = nm[1:]           # one cone to each of the two leaves
        for p in ka:
            for q in kb:
                (x1, y1), (x2, y2) = pos[p], pos[q]; nlines += 1
                xm, ym = (x1 + x2) / 2, (y1 + y2) / 2
                if x1 == x2: anc = 'east' if x1 < 0 else 'west'
                else:
                    side = 'east' if xm < 0 else 'west'
                    up = (x2 - x1) * xm < 0                                # line runs towards the centre when going up
                    anc = ('south ' if up else 'north ') + side
                    if (p, q) in lay['inside']:                            # label on the other side of the line
                        anc = {'north east': 'south west'}[anc]
                out.append(r'\draw (%.2f,%.2f)--(%.2f,%.2f);\node[anchor=%s,inner sep=2pt,font=\small] at (%.2f,%.2f) {$%s$};' % (x1, y1, x2, y2, anc, xm, ym, tex_slice(nm)))
    # leaves, partitions, leftover quivers
    for j, row in enumerate(lay['rows']):
        dims = set()
        for k in row:
            x, y = pos[k]; lam = part[k]; r = L[lam]; dims.add(leaf_dim(r, N, ty))
            star = '' if special(lam, 'C' if th['first'] == 'O' else 'D') else r'\,\ast'
            idx = '^{\\mathrm{%s}}' % k.lstrip('0123456789') if k.endswith('I') else ''
            lab = '$%s%s%s$' % (tex_part(lam), idx, star)
            left = x < 0
            out.append(r'\fill (%.2f,%.2f) circle (2pt);\node[anchor=%s,inner sep=0pt] (p%s) at (%.2f,%.2f) {%s};' % (x, y, 'east' if left else 'west', k, x + (-.18 if left else .18), y, lab))
            if k.endswith('I') and not k.endswith('II'): continue           # the quiver is drawn once, next to II
            W = tuple(a - b for a, b in zip(th['d'], r)); w = flavours(r, N)
            x0 = lay['left'] - width if left else lay['right']
            q = quiver_tex(W, w, ty, x0, y, s)
            if q is None:
                out.append(r'\node[anchor=west,inner sep=0pt,font=\small] at (%.2f,%.2f) {gauge group completely broken};' % (x0 - .3, y))
            else:
                out.append(q)
        assert len(dims) == 1
        out.append(r'\node[anchor=east,inner sep=0pt] at (%.2f,%.2f) {%d};' % (lay['left'] - width - .5, -lay['h'] * j, dims.pop()))
    out.append(r'\node[anchor=east,inner sep=0pt] at (%.2f,%.2f) {$\dim_{\mathbb H}$};' % (lay['left'] - width - .5, .55))
    return '\n'.join(out), len(pos), nlines

def tex_small(v, w, ty):
    idx = [i for i, x in enumerate(v) if x]
    return ' - '.join((r'\Ort(%d)' % v[i] if ty[i] == 'O' else r'\Sp(%d)' % (v[i] // 2)) + (f'[{w[i]}]' if w[i] else '') for i in range(max(idx), min(idx) - 1, -1))

def steps(name):
    """one row per step: groups that break, generators broken = hypers eaten, new neutral hypers, small quiver, slice"""
    th, ty, N, L, E = data(name); rows = []
    for a, b, v, w, nm in sorted(E):
        W = [x - y for x, y in zip(th['d'], L[a])]; after = [x - y for x, y in zip(W, v)]
        eaten = sum(dimG(t, m) - dimG(t, q) for t, m, q in zip(ty, W, after))
        new = leaf_dim(L[b], N, ty) - leaf_dim(L[a], N, ty)
        if all(q <= 1 for q in after): br = 'all that is left'
        else: br = ', '.join('$%s\\to%s$' % (tex_group(ty[i], W[i]), tex_group(ty[i], after[i])) for i in range(len(v) - 1, -1, -1) if v[i])
        rows.append((a, b, br, eaten, new, tex_small(v, w, ty), nm))
    return rows

if __name__ == '__main__':
    for name in THEORIES:
        t, nl, ne = figure(name); print(name, nl, 'leaves', ne, 'lines')
        for r in steps(name): print(r)
