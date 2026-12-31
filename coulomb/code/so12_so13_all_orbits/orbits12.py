"""Exact Hilbert series of the closures of the nilpotent orbits of so(12) and so(13) (of the normalisation, if a closure is not normal), without any quiver.
H = N(x)/(1-x)^(2D), x = t^2, with N palindromic of degree D.  orbloc.cpp gives H at D//2+3 points of the field with 2^61-1 elements, from the fixed points of the torus on
the resolution G x_P n_2.  D//2+1 values determine N, the other two are a check.
  python3 orbits12.py          writes numerators_12_13.json
  python3 orbits12.py test     the same for so(5) to so(11), against ../so5_to_so11_all_orbits/numerators.json, which was computed in another way
Importing this module, before ao.py, makes the new series known to allorders.py and ao.py."""
import sys,subprocess,json,os
import paths12
from jm import partitions,ok,dimorb,special
P=(1<<61)-1; inv=lambda y:pow(y,P-2,P); FILE=os.path.join(paths12.HERE,'numerators_12_13.json')
def orbits(N): return sorted([p for p in partitions(N) if ok('so',p) and p[0]>1],key=lambda p:(-dimorb('so',p),tuple(-x for x in p)))
def solve(A,b):
    n=len(A); M=[r[:]+[c] for r,c in zip(A,b)]
    for i in range(n):
        p=next(j for j in range(i,n) if M[j][i]); M[i],M[p]=M[p],M[i]; z=inv(M[i][i]); M[i]=[y*z%P for y in M[i]]
        for j in range(n):
            if j!=i and M[j][i]: z=M[j][i]; M[j]=[(y-z*w)%P for y,w in zip(M[j],M[i])]
    return [r[-1] for r in M]
def numers(N,lams):
    Dm=max(dimorb('so',l)//2 for l in lams); np=Dm//2+3; x0=1234567
    o=subprocess.run([os.path.join(paths12.HERE,'orbloc'),str(N),str(np),str(x0)],input='\n'.join(' '.join(map(str,l)) for l in lams)+'\n',capture_output=True,text=True); assert o.returncode==0,o.stderr
    R={}
    for l,s in zip(lams,o.stdout.splitlines()):
        D=dimorb('so',l)//2; v=[int(y) for y in s.split('|')[1].split()]; m=D//2+1; x=[x0+i for i in range(np)]
        row=lambda y:[(pow(y,k,P)+(pow(y,D-k,P) if D-k!=k else 0))%P for k in range(m)]; rhs=[a*pow(1-y,2*D,P)%P for a,y in zip(v,x)]
        c=solve([row(y) for y in x[:m]],rhs[:m]); assert all(sum(a*b for a,b in zip(row(y),c))%P==z for y,z in zip(x[m:],rhs[m:])),l
        n=[c[min(k,D-k)] for k in range(D+1)]; assert n[0]==1 and max(n)<1<<50,(l,max(n)); R[l]=(D,n)
    return R
if __name__=='__main__':
    if sys.argv[1:]==['test']:
        from allorders import _N
        for N in range(5,12):
            L=orbits(N); R=numers(N,L); print('so(%d): %d orbits, all equal to the numerators of the other method: %s'%(N,len(L),all((R[l][0],list(R[l][1]))==(_N[l][0],list(_N[l][1])) for l in L)))
    else:
        A={}
        for N in (12,13): L=orbits(N); A.update(numers(N,L)); print('so(%d): %d orbits'%(N,len(L)))
        with open(FILE,'w') as f: f.write('{\n'+',\n'.join('"%s": %s'%('.'.join(map(str,k)),json.dumps(v)) for k,v in A.items())+'\n}\n')
else:
    import allorders
    if os.path.exists(FILE):
        for _k,_v in json.load(open(FILE)).items(): allorders._N.setdefault(tuple(map(int,_k.split('.'))),(_v[0],_v[1]))
    def _numer(lam):                                          # orbits that are in none of the two files are computed here and not stored
        lam=tuple(lam)
        if lam not in allorders._N: allorders._N[lam]=numers(sum(lam),[lam])[lam]
        return allorders._N[lam]
    allorders.numer=_numer
