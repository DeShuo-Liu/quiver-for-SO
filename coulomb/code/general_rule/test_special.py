"""which chains of quiver.py can be written with alternating SO and Sp nodes (rewritings: a single O(2r)[f] = Sp(r)[f+4],  SO(2r+1)[0] = Sp(r)[2]); compared with the special orbits
special (Collingwood-McGovern 6.3.7):  so(odd): the transpose is a partition of so type;  so(even): the transpose is of sp type;  sp: the transpose is of sp type"""
import sys; 
import quiver as Q
from quiver import partitions,ok,special
def same(l):
    node,G=Q.so_chain(l); single={g[0] for g in G if len(g)==1}; idx=sorted(node); assert idx==list(range(min(idx),max(idx)+1))
    lab=lambda i:('SO',) if node[i][0]=='SO' and i not in single else ('SO','Sp') if node[i][0]=='SO' or node[i][2]==2 else ('Sp',)
    cur={a:0 for a in lab(idx[0])}
    for i in idx[1:]: cur={b:min(c+(a==b) for a,c in cur.items()) for b in lab(i)}
    return min(cur.values())
if __name__=='__main__':
    tot={}; bad=0
    for N in range(3,25):
        for l in partitions(N):
            if not ok('so',l) or l[0]==1: continue
            k=same(tuple(l)); s=special('so',l); tot[s,k]=tot.get((s,k),0)+1; bad+=(k==0)!=s
    print('so(3)..so(24): (special, smallest number of SO-SO or Sp-Sp edges): count',dict(sorted(tot.items(),key=str)),' exceptions to "special = alternating":',bad)
    m=0;t=0;bad=0
    for n in range(1,10):
        for l in partitions(2*n):
            if not ok('sp',l) or l[0]==1: continue
            node,G=Q.sp_chain(tuple(l)); minus=any(v[0]=='SO-' for v in node.values()); t+=1; bad+=minus==special('sp',l)
    print('sp(1)..sp(9): %d orbits, exceptions to "special = no SO- node": %d'%(t,bad))
