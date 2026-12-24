"""Build the note. Figures and table rows come from the programs, the text from template.tex."""
import sys
from higgsing import *
from figures import figure, table, tex_part, tex_slice, NICE

f9, l9, e9 = figure('so9'); f8, l8, e8 = figure('so8')
assert (l9, e9, l8, e8) == (14, 16, 12, 15)

order = [r'\Ort(1)[2]', r'\Ort(1)[4]', r'\Ort(1)[6]', r'\Ort(1)[8]', r'\Sp(1)[5]', r'\Sp(1)[8]', r'\Sp(1)[4]',
         r'\Ort(1) - \Sp(1)[3]', r'\Ort(1) - \Sp(1)[2] - \Ort(1)', r'\Sp(1)[2] - \Ort(2) - \Sp(1)[2]',
         r'\Ort(1) - \Sp(1)[1] - \Ort(2) - \Sp(1)[2]', r'\Ort(1) - \Sp(1)[1] - \Ort(2) - \Sp(1)[1] - \Ort(1)',
         r'\Ort(1) - \Sp(1)[1] - \Ort(2) - \Sp(1) - \Ort(2) - \Sp(1)[1] - \Ort(1)']
T = {k[0]: (k[1], v) for k, v in table().items()}
assert set(T) == set(order)
rows, count = [], {'so9': 0, 'so8': 0}
def step(a, b): return r'$%s\to%s$' % (tex_part(a), tex_part(b))
for q in order:
    nm, v = T[q]
    for n in v: count[n] += len(v[n])
    rows.append(r'$%s$ & $%s$ & %s & %s\\' % (q.replace(' - ', '{-}'), tex_slice(nm), ', '.join(step(a, b) for a, b in v['so9']), ', '.join(step(a, b) for a, b in v['so8'])))
assert count == {'so9': 16, 'so8': 11}                       # 11 because I and II are one row here
src = open(sys.argv[1]).read()
src = src.replace('%%FIG9%%', f9).replace('%%FIG8%%', f8).replace('%%ROWS%%', '\n'.join(rows))
assert '%%' not in src
open(sys.argv[2], 'w').write(src)
