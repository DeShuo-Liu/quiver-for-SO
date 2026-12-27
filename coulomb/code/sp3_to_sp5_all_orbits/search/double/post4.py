"""post3 with a filter in front: only the groups of copies whose series agrees with the orbit through t^8 go to the all-orders test.  python3 post4.py file part parts"""
import sys,time
from post3 import *
from multiprocessing import Pool
def one(a):
    L=a; J=[]; out=[]; n8=0
    for l in L: who,N,E=parse(l); J.append((who,N,E,sectors3(N,E)))
    R=ser([g(N,E)+(sh,2) for who,N,E,sh in J],4,2)
    K=[]
    for (who,N,E,sh),r in zip(J,R):
        for G in SG(len(sh).bit_length()-1):
            if any(isinstance(r[x],str) for x in G): continue
            s=[sum(r[x][k] for x in G) for k in range(9)]
            if any(s[1::2]): continue
            for w in who:
                if s[::2]==list(series(w,4)): K.append((w,N,E,[sh[x] for x in G],len(sh)))
    if K:
        for (w,N,E,sh,t),r in zip(K,ev([g(N,E)+(sh,2) for w,N,E,sh,t in K])):
            if not any(isinstance(x,str) for x in r) and tuple(sum(x[i] for x in r)%P for i in (0,1))==orbs(w): out.append((w,N,E,sh,t))
    return len(K),out
if __name__=='__main__':
    f=sys.argv[1]; L=[l for l in open(f).read().splitlines() if '>>' in l or '<<' in l]; t=time.time(); B=[L[i:i+40] for i in range(0,len(L),40)]
    if len(sys.argv)>2: p,q=int(sys.argv[2]),int(sys.argv[3]); B=B[p::q]
    n8=0; hit=[]
    for k,b in enumerate(B):
        a,o=one(b); n8+=a; hit+=o
        if k%10==0: print(k,'of',len(B),n8,len(hit),'%.0fs'%(time.time()-t),flush=True)
    print('# %s: %d with triple edges, %d agree through t^8, %d equal to all orders, %.0fs'%(f,sum(map(len,B)),n8,len(hit),time.time()-t),flush=True)
    for w,N,E,sh,tot in hit: print(w+' | '+txt(N,E,sh,tot))
