"""Read the drawn quivers and lines back from the .tex and compare them with the partitions printed next to them.
Uses only: rank of M^i = sum_j max(lambda_j - i, 0), box on node i = number of parts equal to i, and the node sizes of the two quivers."""
import re, sys
src = open(sys.argv[1]).read()
figs = re.findall(r'\\begin\{tikzpicture\}\[x=1cm,y=1cm\]\n(.*?)\\end\{tikzpicture\}', src, re.S)
assert len(figs) == 2
D = {'so9': ((8, 6, 6, 4, 4, 2, 2), 'OSOSOSO'), 'so8': ((6, 6, 4, 4, 2, 2), 'SOSOSO')}
def part(t):
    t = re.sub(r'\^\{\\mathrm\{I+\}\}|\\,\\ast|\$', '', t).strip()[1:-1]
    out = []
    for q in t.split(','):
        a, _, m = q.partition('^'); out += [int(a)] * int(m or 1)
    return tuple(out)
def dimH(lam, sp):                                  # half the dimension of the nilpotent orbit (Collingwood-McGovern)
    col = [sum(1 for p in lam if p > k) for k in range(lam[0])]; odd = sum(1 for p in lam if p % 2); s = sum(c * c for c in col); N = sum(lam)
    d = N * (N + 1) // 2 - (s + odd) // 2 if sp else N * (N - 1) // 2 - (s - odd) // 2
    assert d % 2 == 0; return d // 2
for (name, (d, ty)), f in zip(D.items(), figs):
    n = len(d); lab = {}
    for x, y, t in re.findall(r'\\fill \((-?[\d.]+),(-?[\d.]+)\) circle.*?\{(\$.*?\$)\};', f): lab[(float(x), float(y))] = t
    nodes = [(float(x), float(y), g) for x, y, g in re.findall(r'\\nd\{(-?[\d.]+)\}\{(-?[\d.]+)\}\{(.*?\))\}', f)]
    boxes = {(float(x), float(y)): int(b) for x, y, b in re.findall(r'\\bx\{(-?[\d.]+)\}\{(-?[\d.]+)\}\{(\d+)\}', f)}
    dims = {float(y): int(v) for y, v in re.findall(r'at \(-?[\d.]+,(-?[\d.]+)\) \{(\d+)\};', f)}
    right = sorted({x for x, y, g in nodes if x > 0}); left = sorted({x for x, y, g in nodes if x < 0})
    assert len(right) == len(left) == n
    seen = 0
    for (x, y), t in lab.items():
        lam = part(t); r = [sum(max(p - i, 0) for p in lam) for i in range(1, n + 1)]
        assert dims[y] == dimH(lam, name == 'so9'), (t, dims[y])
        if r'\mathrm{I}}' in t: continue             # drawn once, next to II
        cols = left if x < 0 else right
        want = {}
        for i in range(n):
            m = d[i] - r[i]; X = cols[n - 1 - i]
            if m >= 2: want[X] = ((r'\SO(%d)' % m) if ty[i] == 'O' else (r'\Sp(%d)' % (m // 2)), lam.count(i + 1))
        got = {X: (g, boxes.get((X, Y), 0)) for X, Y, g in nodes if Y == y and X in cols}
        assert got == want, (t, got, want); seen += 1
    lines = re.findall(r'\\draw \((-?[\d.]+),(-?[\d.]+)\)--\((-?[\d.]+),(-?[\d.]+)\);\\node\[anchor=.*?\{\$(.*?)\$\};', f)
    for x1, y1, x2, y2, s in lines:
        a, b = lab[(float(x1), float(y1))], lab[(float(x2), float(y2))]
        dd = dimH(part(b), name == 'so9') - dimH(part(a), name == 'so9')
        k = int(re.search(r'_\{(\d+)\}', s).group(1)); fam = s.lstrip('2')[0]
        assert dd == {'A': 1, 'D': 1, 'c': k, 'd': 2 * k - 3}[fam], (a, b, s, dd)
    print(name, len(lab), 'leaves,', len(lines), 'lines,', seen, 'quivers: drawing agrees with the partitions, dimensions of leaves and slices agree')
