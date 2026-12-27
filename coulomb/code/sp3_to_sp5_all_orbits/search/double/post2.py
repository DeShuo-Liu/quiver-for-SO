"""like post.py, but the codimension-two types are tested first (for every group of copies), then the series, then all orders"""
import sys,time
from post import *
from multiprocessing import Pool
SL={}
# targets that are slices in a nilpotent cone: Nsp3_S2.2.2 and so on
def need(w):
    if w.startswith('N') and w not in CI: reg_slice(w[1:3],tuple(int(x) for x in w.split('_S')[1].split('.')),w)
def pre(l):
    who,N,E=parse(l); sh=sectors(N,E); k=len(sh).bit_length()-1; ok=[]
    n,e=g(N,E)
    for G in SG(k):
        ty=qtypes(N,E,[sh[x] for x in G])
        for w in who:
            if SL[w] is None and 'odd' not in ty or ty==SL[w]: ok.append((w,G))
    return (l,N,E,sh,ok) if ok else None
def go(lines,K=4,pool=None):
    for l in lines:
        for w in l.split('|')[0].strip().split(','):
            need(w)
            if w in COV: SL[w]=None; continue
            if w not in SL: SL[w]=slices(w) if w not in CI else {'D%d'%(sum(int(x) for x in w.split('_S')[1].split('.'))//2+1)} if w[1:3]=='sp' else {'A%d'%(sum(int(x) for x in w.split('_S')[1].split('.'))-2)}
    with Pool(4) as p: C=[x for x in p.map(pre,lines,chunksize=200) if x]
    J=[]
    for l,N,E,sh,ok in C: J.append((N,E,sh,ok,sorted({x for w,G in ok for x in G})))
    H=[]
    for a in range(0,len(J),5000):
        R=ser([g(N,E)+([sh[x] for x in use],2) for N,E,sh,ok,use in J[a:a+5000]],K,2)
        for (N,E,sh,ok,use),r in zip(J[a:a+5000],R):
            for w,G in ok:
                q=[r[use.index(x)] for x in G]
                if any(isinstance(x,str) for x in q): continue
                v=[sum(x[j] for x in q) for j in range(2*K+1)]
                if (v==tseries(w,2*K) if w in CI else v[::2]==series(w,K) and not any(v[1::2])): H.append((w,N,E,[sh[x] for x in G],len(sh)))
    R=ev([g(N,E)+(sh,2) for w,N,E,sh,tot in H]); out=[]
    for (w,N,E,sh,tot),r in zip(H,R):
        if any(isinstance(x,str) for x in r): continue
        if tuple(sum(x[i] for x in r)%P for i in (0,1))==orbs(w): out.append((w,N,E,sh,tot))
    return len(C),len(H),out
if __name__=='__main__':
    K=int(sys.argv[1])
    for f in sys.argv[2:]:
        L=open(f).read().splitlines(); t=time.time()
        if not L: print('# %s: no candidates'%f); continue
        c,h,res=go(L,K)
        with open(f.replace('.txt','')+'.hit','w') as o:
            for w,N,E,sh,tot in sorted(res,key=lambda x:(x[0],len(x[1]),str(x[1]))): o.write(w+' | '+txt(N,E,sh,tot)+'\n')
        print('# %s: %d candidates, %d with the right types, %d agree through x^%d, %d equal to all orders, %.0fs'%(f,len(L),c,h,K,len(res),time.time()-t),flush=True)
