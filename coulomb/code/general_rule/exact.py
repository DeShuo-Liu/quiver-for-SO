"""python3 exact.py so|sp N out.json     exact series of all nonzero orbits from the resolution of the closure, no quiver.  out.json: partition -> [D, numerator over (1-t^2)^(2D)]"""
import sys,json,os,time
import quiver as Q
from series import numerator
alg,N,f=sys.argv[1],int(sys.argv[2]),sys.argv[3]; A=json.load(open(f)) if os.path.exists(f) else {}
for l in Q.orbits(alg,N):
    k='.'.join(map(str,l))
    if k in A: continue
    t=time.time(); D=Q.dimorb(alg,l)//2; n=numerator('orbit_series',alg,N,l,D); assert n[0]==1; A[k]=[D,n]; json.dump(A,open(f,'w')); print(k,D,'%.1fs'%(time.time()-t),flush=True)
print('done',len(A),'orbits')
