import sys,json
from cov import *
from multiprocessing import Pool
n=int(sys.argv[1])
from chain import parts,okC,dimC
L=sorted([p for p in parts(2*n) if okC(p) and p[0]>1],key=dimC)
def job(a):
    lam,J,mu,d=a; v,s=H(lam,mu,d); return lam,J,mu,d,v,s
if __name__=='__main__':
    J=[(lam,)+c for lam in L for c in characters(lam)]
    with Pool(2) as p: R=p.map(job,J,chunksize=1)
    out={}
    for lam,j,mu,d,v,s in R:
        nm='sp%d_'%n+'.'.join(map(str,lam)); o=orbs(nm); so=series(nm,4)
        key=nm+'~'+''.join(map(str,j)); out[key]=dict(D=NS[nm][0],points=[(a+b)%P for a,b in zip(v,o)],series=[a+b for a,b in zip(so,s)],odd=s,mu=mu,deg=d)
        print(key,'D=%d'%NS[nm][0],'odd part',s,'cover',out[key]['series'],flush=True)
    json.dump(out,open('cov%d.json'%n,'w'))
