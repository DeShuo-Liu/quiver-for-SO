"""python3 test_mixed.py so 6 15 ;  python3 test_mixed.py sp 3 9        all quivers of mixed.py against the exact series, to all orders in t (values at two points)"""
import sys,time,mixed
import quiver as Q
from normal_form import key,form
from allorders import values,exact
alg,a,b=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]); tot=bad=dbl=0
for n in range(a,b+1):
    for l,W in ([((2,2)+(1,)*(n-4),mixed.minimal_so(n)),((3,)+(1,)*(n-3),mixed.next_so(n))] if alg=='so' else [((2,)+(1,)*(2*n-2),mixed.minimal_sp(n))]):
        t=time.time(); U={}; [U.setdefault(key(form(*w)),w) for w in W]; U=list(U.values()); assert all(sum(x[1] for x in N)==Q.dimorb(alg,l)//2 for N,E,sh in U); e=exact(alg,l); d=[w for w,r in zip(U,values([w+(0,) for w in U])) if r!=e]
        k=sum(any(x[2] in '<>' for x in E) for N,E,sh in U); tot+=len(U); dbl+=k; bad+=len(d); print('%s(%d) %s: %d different quivers, %d with a double edge, series different from the orbit: %d   %.0fs'%(alg,n,'(%d,%d,1..)'%l[:2],len(U),k,len(d),time.time()-t),*map(mixed.text,d),flush=True)
print('quivers: %d, with a double edge: %d, different from the orbit: %d'%(tot,dbl,bad))
