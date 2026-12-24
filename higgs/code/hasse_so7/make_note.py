"""Build the note: python3 make_note.py template.tex out.tex. The figure and the table rows come from the programs."""
import sys
from higgsing import *
from figures import figure, steps, tex_part, tex_slice

fig, nl, ne = figure('so7')
assert (nl, ne) == (8, 8)
rows, S = [], steps('so7')
for a, b, br, eaten, new, q, nm in S:
    rows.append(r'$%s\to%s$ & %s & %d & %d & $%s$ & $%s$\\' % (tex_part(a), tex_part(b), br, eaten, new, q.replace(' - ', '{-}'), tex_slice(nm)))
# totals along every path from the origin to the top
def paths(l):
    out = [(e + x, n + y) for a, b, _, e, n, _, _ in S if a == l for x, y in paths(b)]
    return out or [(0, 0)]
assert set(paths((1,) * 6)) == {(35, 9)}
src = open(sys.argv[1]).read().replace('%%FIG%%', fig).replace('%%ROWS%%', '\n'.join(rows))
assert '%%' not in src
open(sys.argv[2], 'w').write(src)
