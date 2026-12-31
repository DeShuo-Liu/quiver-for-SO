"""The list against all exact matches of the searches (search/matches.txt): every match is one of the listed quivers in another form, and no quiver is listed twice (equiv.py)"""
from sp6 import *
from equiv import classes
from quivers import copies as lattice
import re
def E2(s): return [(int(m[1]),int(m[3]),m[2]) for m in (re.match(r'(\d+)(-|>>>|<<<|>>|<<|>|<|=|R|L)(\d+)$',w) for w in s.split())]
M={}
for l in open(os.path.join(HERE,'search','matches.txt')):
    w=[x.strip() for x in l.split('|')]
    if w[0] in SER: M.setdefault(w[0],[]).append((nodes(w[1]),E2(w[2]),lattice(w[3]),None))
n=0; other=[]
for r in load():
    if not r['quivers']: assert r['target'] not in M; continue
    Q=[as_c(q['N'],q['E'])+(q['sh'],k+1) for k,q in enumerate(r['quivers'])]; L=M.get(r['target'],[]); n+=len(L)
    for c in classes(Q+L,key=lambda q:q[:3]):
        k=[x[3] for x in c if x[3]]; assert len(k)<=1,(r['lam'],k)
        if k: print('%-26s no. %d: %d matches'%(short(r['lam']),k[0],len(c)-1),flush=True)
        else: other.append((r['target'],c[0]))
print(n,'matches,',len(other),'different quivers that are not in the list',*other)
