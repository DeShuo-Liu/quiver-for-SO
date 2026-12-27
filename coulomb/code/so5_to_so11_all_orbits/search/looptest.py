"""Exact test of loop quivers: all subgroups of copies, to all orders in t.  Prints target | nodes | edges | copies."""
import sys,os; sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import paths
from testout import test
K=0; L=open(sys.argv[1]).read().splitlines()
for w,N,E,sh,tot in test(L):
    K+=1; print('%s | %s | %s | %s | %d of %d%s'%(w,' '.join('%s%d%s'%(t,r,'[%d]'%f if f else '') for t,r,f in N),' '.join('%d%s%d'%(i,s,j) for i,j,s in E),';'.join(''.join(map(str,s)) for s in sh),len(sh),tot,' box' if any(s[i] and N[i][2] for s in sh for i in range(len(N))) else ''))
print('# %d candidates, %d equal to all orders'%(len(L),K))
