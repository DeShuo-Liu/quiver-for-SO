"""Python side of allord.cpp: exact comparison of many quivers with the orbits, at two points of the field with 2^61-1 elements."""
import subprocess,os
import paths
from allorders import numer,P,inv
from fractions import Fraction
H=os.path.dirname(os.path.abspath(__file__)); EXE=os.path.join(H,'allord'); V=[int(x) for x in subprocess.run([EXE,'points'],capture_output=True,text=True).stdout.split()]
_o={}
def orb(lam):
    lam=tuple(lam)
    if lam not in _o:
        D,n=numer(lam); r=[]
        for v in V: x=pow(v,48,P); r.append(sum(y*pow(x,i,P) for i,y in enumerate(n))%P*inv(pow(1-x,2*D,P))%P)
        _o[lam]=tuple(r)
    return _o[lam]
def line(i,nodes,edges,shifts=None,masks=(0,)):
    """nodes (T,r,f) or (T,r,f,loop); T 'a' is U(r) with an adjoint"""
    N=[]
    for z in nodes:
        T,r,f=z[:3]; lp=z[3] if len(z)>3 else 0
        if T=='a': T,lp='u',1
        N.append('%s %d %d %d'%(T,r,f,lp))
    shifts=shifts or [(0,)*len(nodes)]
    return '%s|%s|%s|%s|%s'%(i,','.join(N),','.join('%d %s %d'%(a,k,b) for a,b,k in edges),';'.join(' '.join(map(str,s)) for s in shifts),','.join(map(str,masks)))
def run(jobs):
    """jobs: list of (nodes, edges, shifts, masks); returns for each a list over shifts of (None or a list over masks of value pairs)"""
    p=subprocess.run([EXE],input='\n'.join(line(i,*j) for i,j in enumerate(jobs))+'\n',capture_output=True,text=True); assert p.returncode==0,p.stderr
    out=[]
    for l,j in zip(p.stdout.splitlines(),jobs):
        w=l.split(' :')[1].split(); ns=len(j[2]) if len(j)>2 and j[2] else 1; nm=len(j[3]) if len(j)>3 and j[3] else 1; k=0; res=[]
        for _ in range(ns):
            if w[k]=='bad': res.append(None); k+=1
            else: res.append([tuple(int(y) for y in x.split(',')) for x in w[k:k+nm]]); k+=nm
        out.append(res)
    return out
def total(res): return tuple(sum(r[0][i] for r in res)%P for i in (0,1))
if __name__=='__main__':
    from so8_all import TABLE,MORE,show
    import time
    t=time.time(); J=[]
    for lam,name,q,e,opt in TABLE+MORE: J.append((q,e,opt.get('shifts'),[0]+([sum(1<<i for i in opt['common'])] if opt.get('common') else [])))
    for (lam,name,q,e,opt),res in zip(TABLE+MORE,run(J)):
        v=tuple(sum(sum(m[i] for m in r) for r in res)*inv(len(res[0]))%P for i in (0,1)); print(lam,show(q,e),v==orb(lam))
    print('%.2fs'%(time.time()-t))
