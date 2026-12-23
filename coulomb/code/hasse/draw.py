"""Draws the Hasse diagrams: writes diagrams.tex, which so_hasse_diagrams.tex reads.

python3 draw.py               writes diagrams.tex from positions.json
python3 draw.py layout 17     looks for new positions for so(17) with layout.c (needs a C compiler) and stores them in positions.json

The rows are the dimensions of the orbits.  The horizontal positions, and the places of the labels on the lines, have no meaning:
layout.c chose them so that lines cross rarely and nothing overlaps."""
import sys, os, json, subprocess
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from orbits import dimension, very_even, special, diagram, text
HERE = os.path.dirname(os.path.abspath(__file__)); FILE = os.path.join(HERE, 'positions.json')
SIZE, LSIZE, H, LH, PT = 9, 7.5, 0.46, 0.26, 0.03515                    # font sizes of orbits and slices (pt), heights of both (cm)
#  N : largest width and distance of the rows (cm), pull towards the middle
PLAN = {5: (2.4, 1.2, .05), 6: (2.6, 1.2, .05), 7: (3.4, 1.2, .02), 8: (5.6, 1.2, .02), 9: (6.4, 1.2, .02), 10: (7.2, 1.2, .02), 11: (7.6, 1.35, .02), 12: (9.0, 1.35, .02),
        13: (8.6, 1.18, .015), 14: (8.8, 1.05, .015), 15: (11.8, 1.12, .01), 16: (12.8, 1.12, .01), 17: (20.0, 1.0, .008)}

def orbit_width(p):
    c = Counter(p); u = 0.8 + sum(0.515 * len(str(k)) + (0.42 * len(str(v)) + 0.06 if v > 1 else 0) for k, v in c.items()) + 0.45 * (len(c) - 1)
    return (u + 0.55 * very_even(p) + 0.45 * (not special(p))) * SIZE * PT + 0.12
def slice_width(s): return (0.75 + 0.42 * len(str(s[1])) + 0.52 * (s[2] == 2)) * LSIZE * PT + 0.04
def orbit_tex(p, a):
    s = '(' + ','.join(str(k) if v == 1 else '%d^{%d}' % (k, v) for k, v in sorted(Counter(p).items(), reverse=True)) + ')'
    return '$' + s + ['', r'^{\mathrm{I}}', r'^{\mathrm{II}}'][a] + ('' if special(p) else r'^{\ast}') + '$'
def slice_tex(s): return '$%s%s_{%d}$' % ('2' if s[2] == 2 else '', s[0], s[1])
def rows(orbits):
    dims = sorted({dimension(p) for p, _ in orbits}, reverse=True); return dims, [dims.index(dimension(p)) for p, _ in orbits]

def layout(N, seeds=28, moves=3000000):
    W, sep, pull = PLAN[N]; orbits, lines = diagram(N); dims, r = rows(orbits); no = {v: i for i, v in enumerate(orbits)}; exe = os.path.join(HERE, 'layout')
    subprocess.run(['cc', '-O3', '-o', exe, exe + '.c', '-lm'], check=True)
    problem = '%d %d %g %g %g %g\n' % (len(orbits), len(lines), W, sep, H, LH) + ''.join('%d %.3f\n' % (i, orbit_width(p)) for i, (p, _) in zip(r, orbits)) + ''.join('%d %d %.3f\n' % (no[a], no[b], slice_width(s)) for a, b, s in lines)
    run = lambda seed: [float(z) for z in subprocess.run([exe, str(seed), str(moves), str(pull)], input=problem, capture_output=True, text=True).stdout.split()]
    with ThreadPoolExecutor(os.cpu_count()) as ex: best = min(ex.map(run, range(1, seeds + 1)))
    os.remove(exe); print('so(%d): %d crossings, %d lines over an orbit, %d labels touched' % ((N,) + tuple(best[1:4])))
    return store(N, best[4:4 + len(orbits)], best[4 + len(orbits):])
def store(N, x, t):
    orbits, lines = diagram(N); X = {text(*v): z for v, z in zip(orbits, x)}; T = {text(*a) + ' > ' + text(*b): z for (a, b, s), z in zip(lines, t)}
    for p, a in orbits:                                                 # orbit I to the left of orbit II
        i, ii = text(p, 1), text(p, 2)
        if a == 1 and X[i] > X[ii]:
            X[i], X[ii] = X[ii], X[i]
            for e in [e for e in T if i in e.split(' > ')]:
                f = ' > '.join(ii if z == i else z for z in e.split(' > ')); T[e], T[f] = T[f], T[e]
    return dict(orbits=X, labels=T)

def picture(N, pos):
    orbits, lines = diagram(N); dims, r = rows(orbits); sep = PLAN[N][1]; x = {v: pos['orbits'][text(*v)] for v in orbits}; y = {v: -i * sep for v, i in zip(orbits, r)}; out = []
    left = min(x[v] - orbit_width(v[0]) / 2 for v in orbits); f = max(1, min(1.5, PLAN[N][0] / (max(x.values()) - min(x.values()) + 2))); mid = left + 1
    x = {v: mid + f * (x[v] - mid) for v in orbits}; left = min(x[v] - orbit_width(v[0]) / 2 for v in orbits)     # stretching to the full width cannot cause overlaps
    for i, d in enumerate(dims): out.append(r'\node[dm] at (%.2f,%.2f) {%d};' % (left - 0.4, -i * sep, d))
    for v in orbits: out.append(r'\node[orb] at (%.2f,%.2f) {%s};' % (x[v], y[v], orbit_tex(*v)))
    for a, b, s in lines:                                               # the line stops on both sides of its label
        t = pos['labels'][text(*a) + ' > ' + text(*b)]; x1, y1, x2, y2 = x[a], y[a] - H / 2, x[b], y[b] + H / 2; dx, dy = x2 - x1, y2 - y1
        g = min((slice_width(s) / 2 + 0.03) / abs(dx) if dx else 9, (LH / 2 + 0.03) / abs(dy)); at = lambda z: '(%.3f,%.3f)' % (x1 + z * dx, y1 + z * dy)
        out.append(r'\draw %s--%s %s--%s;\node[sl] at %s {%s};' % (at(0), at(t - g), at(t + g), at(1), at(t), slice_tex(s)))
    return '\\expandafter\\def\\csname hasse%d\\endcsname{%%\n%s}\n' % (N, '\n'.join(out))

if __name__ == '__main__':
    P = json.load(open(FILE)) if os.path.exists(FILE) else {}
    if len(sys.argv) > 2 and sys.argv[1] == 'layout':
        for N in sys.argv[2:]: P[N] = layout(int(N))
        json.dump(P, open(FILE, 'w'), indent=0, sort_keys=False)
    with open(os.path.join(HERE, 'diagrams.tex'), 'w') as f:
        f.write('% written by draw.py\n' + ''.join(picture(int(N), P[N]) for N in sorted(P, key=int)))
    print('diagrams.tex written for N =', ', '.join(sorted(P, key=int)))
