"""Values of a monopole formula, without a cutoff on the fluxes, at two points of the field with P = 2^61-1 elements (allorders.cpp), and of the exact series of the orbits."""
import subprocess,json,os
from series import binary
from heighttwo import numerator,value
P=(1<<61)-1; HERE=os.path.dirname(os.path.abspath(__file__)); EX={}
def points(): return [int(x) for x in subprocess.run([binary('allorders'),'points'],capture_output=True,text=True,check=True).stdout.split()]
def exact(alg,l):
    """the orbit at the two points: height two from its representations, all others from the files in exact/"""
    l=tuple(l)
    if not EX:
        for f in ('so5_to_so13','so14','so15','so16'): EX.update({tuple(map(int,k.split('.'))):v for k,v in json.load(open(os.path.join(HERE,'exact',f+'.json'))).items()})
    D,nu=numerator(alg,l) if l[0]==2 or l[0]==3 and set(l[1:])=={1} else EX[l]
    return tuple(value(nu,D,pow(v,48,P),P) for v in points())                 # t^2 = v^48
def values(jobs):
    """jobs: (nodes (type, rank, box[, loop]), edges, lattice copies, bit mask of nodes with a sign (-1)^(flux sum)) -> value at the two points, or None if too large.  Type 'a' is a U node with a loop."""
    L=[]
    for i,(N,E,sh,sign) in enumerate(jobs):
        nd=','.join('%s %d %d %d'%(('u' if x[0]=='a' else x[0],)+tuple(x[1:3])+(1 if x[0]=='a' else x[3] if len(x)>3 else 0,)) for x in N)
        L.append('%d|%s|%s|%s|0|%d'%(i,nd,','.join('%d %s %d'%(a,k,b) for a,b,k in E),';'.join(' '.join(map(str,s)) for s in sh or [(0,)*len(N)]),sign))
    r=subprocess.run([binary('allorders')],input='\n'.join(L)+'\n',capture_output=True,text=True); assert r.returncode==0,r.stderr
    out=[None]*len(jobs)
    for l in r.stdout.splitlines():
        i,w=l.split(' :'); w=w.split(); out[int(i)]=None if 'bad' in w else tuple(sum(int(x.split(',')[k]) for x in w)%P for k in (0,1))
    return out
def folded_values(Q):
    """the quivers of rule 2 (quiver.folded): the even sum is (H + H with signs)/2, the exchange of the two legs (H + H of equal fluxes on the legs)/2"""
    J=[]; W=[]
    for nd,ed,even,ex in Q:
        W.append(len(J)); J.append((nd,ed,None,0)); n=len(nd)
        if even: J.append((nd,ed,None,sum(1<<i for i in even)))
        if ex: assert nd[-1]==nd[-2]; J.append(([x+(0,) for x in nd[:-2]]+[nd[-1][:2]+(2*nd[-1][2],2)],[(i,j,'=' if j==n-2 else k) for i,j,k in ed if j<n-1],None,0))
    R=[values([j])[0] for j in J]; h=pow(2,P-2,P); out=[]                      # one at a time, the large ones need up to 9 GB
    for (nd,ed,even,ex),i in zip(Q,W): out.append(R[i] if not (even or ex) else None if None in (R[i],R[i+1]) else tuple((x+y)*h%P for x,y in zip(R[i],R[i+1])))
    return out
