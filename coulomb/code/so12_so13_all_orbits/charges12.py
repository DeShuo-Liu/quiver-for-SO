"""Symmetry check of the quivers in quivers.json (or of a list).  The topological charges of the U(r) and SO(2) nodes at t^2 must be the roots of so(N) restricted to a
subtorus, and the series with these charges must be the character of the orbit closure (../so5_to_so11_all_orbits/refine.py).  Here also with a common reflection of SO(2r)
nodes, H = (H+ + H-)/2, and with a U(r) node whose fluxes have an even sum.
  python3 charges12.py [processes]      all quivers; results in charges.txt, quivers that are already there are not repeated"""
import sys,random,subprocess,itertools,os,time
from collections import Counter
from multiprocessing import Pool
import paths12,orbits12
from refine import embed,orbit_series,MP,txt,currents
from quivers import snodes,sedges,scopies,nodes,edges,copies as pcopies
from cls import normal,key
from words import allsp
import loopcharge
EXE=os.path.join(paths12.HERE,'serz12'); HF=(MP+1)//2
def ser(N,E,sh,w,K):
    l=txt(N,E)+'|'+';'.join(' '.join(map(str,s)) for s in sh)+'|'+' '.join(map(str,w)); p=subprocess.run([EXE,str(K)],input=l+'\n',capture_output=True,text=True,env=dict(os.environ,OMP_NUM_THREADS='1')); assert p.returncode==0,p.stderr
    v=[int(x) for x in p.stdout.split()]; assert not any(v[1::2]); return v[::2]
def currents_refl(N,E,O):
    """charges at t^2 of a chain with integer fluxes and a common reflection on the nodes O (an O(2) node has no charge); charges are doubled as in refine.py"""
    ch=[i for i,x in enumerate(N) if x[:2]==('d',1) and i not in O]; pos={i:k for k,i in enumerate(ch)}; q=len(ch); zero=(0,)*q; tot=Counter(); two=sum(N[i][1]==1 for i in O)
    assert list(E)==[(j-1,j,'-') for j in range(1,len(N))] and all(x[0] in 'dbc' for x in N)
    for refl in (False,True):
        def pts(i):
            T,r,f=N[i]; out=[]
            for x in itertools.combinations_with_replacement(range(2,-1,-1),r):
                if refl and i in O and all(x): continue
                V=-sum(2*(abs(x[a]-x[b])+abs(x[a]+x[b])) for a in range(r) for b in range(a+1,r)); F=sum(x); V-={'c':4,'b':2,'d':0}[T]*F; c=Counter()
                if i in pos:
                    J=[0]*q; J[pos[i]]=2*F; c[tuple(J)]+=1
                    if F: J[pos[i]]=-2*F; c[tuple(J)]+=1
                else: c[zero]=2 if T=='d' and all(x) else 1
                out.append((x,V+f*F,c))
            return out
        def ed(a,b,x,y): return sum(abs(p+r)+abs(p-r) for p in x for r in y)+(sum(y) if a[0]=='b' else 0)+(sum(x) if b[0]=='b' else 0)
        cur=[(x,{V:c}) for x,V,c in pts(0)]
        for j in range(1,len(N)):
            new=[]
            for y,V,c in pts(j):
                D={}
                for x,DD in cur:
                    e=ed(N[j-1],N[j],x,y)+V
                    for E2,c2 in DD.items():
                        z=D.setdefault(E2+e,Counter())
                        for u,v in c2.items():
                            for w,t in c.items(): z[tuple(g+h for g,h in zip(u,w))]+=v*t
                m=min(D); new.append((y,{a:b for a,b in D.items() if a<=m+2}))
            cur=new
        for x,D in cur:
            for a,c in D.items():
                if a==2: tot.update(c)
        tot[zero]+=q-(two if refl else -two)                  # Casimirs of degree one at flux zero: SO(2) gives +1, O(2)^- gives -1
    assert all(v%2==0 for v in tot.values()); return ch,Counter({k:v//2 for k,v in tot.items() if v})
def check(lam,N,E,sh,O=(),even=None,K=3,seed=1,limit=60):
    n=sum(lam)
    if O: ch,cur=currents_refl(N,E,O)
    else:
        ch,cur=currents(N,E,sh)
        if even is not None: i=ch.index(even); cur=Counter({k:v for k,v in cur.items() if k[i]%4==0})      # doubled charges
    if sum(cur.values())!=n*(n-1)//2: return 'currents %d'%sum(cur.values())
    if not ch: return 'no charges'
    rng=random.Random(seed); w=[1]*len(N)
    for i in ch: w[i]=rng.randrange(2,MP-1)
    p=ser(N,E,sh,w,K)
    if O or even is not None:
        R=[(('e' if i in O else 'v' if i==even else x[0]),)+tuple(x[1:]) for i,x in enumerate(N)]; p=[(a+b)*HF%MP for a,b in zip(p,ser(R,E,sh,w,K))]
    k=0
    for im in embed(n,cur):
        if all(orbit_series(lam,im,[w[i] for i in ch],KK,rng)==p[:KK+1] for KK in ((2,K) if K>2 else (K,))): return 'ok'
        k+=1
        if k>=limit: break
    return ('charges differ (%d embeddings tried)'%k) if k else 'wrong symmetry'
FILE=os.path.join(paths12.HERE,'charges.txt')
def jobs():
    """the quivers of the list, then the classes of classes.json that are not there in the same form: (kind, partition, nodes, edges, copies, reflection, even, K)"""
    from final12 import load as classes
    from quivers12 import load
    J=[]
    for r in load():
        for i,q in enumerate(r['quivers']):
            k={'':'tree','refl':'reflection','even':'even','loop':'loop'}[q['kind']]; J.append(('chain' if i==0 and k=='tree' else k,r['lam'],q['N'],q['E'],q['sh'],q['ortho'],q['even'],3))
    J+=[('tree',tuple(int(x) for x in t.split('_')[1].split('.')),N,E,sh,(),None,3) for t,N,E,sh,box,al in classes()]
    return list({same(*j[:5]):j for j in reversed(J)}.values())[::-1]
def same(k,lam,N,E,sh):
    """the same for a tree or a chain in another order of the nodes, or with SO(2r+1) written as Sp(r)"""
    return (lam,)+((k,snodes(N),sedges(E),scopies(sh)) if k in ('reflection','even','loop') else (key(*normal(allsp(N,E),E,sh)),))
def read():
    """charges.txt as a dictionary: same(...) -> result"""
    R={}
    for l in open(FILE) if os.path.exists(FILE) else ():
        k,t,n,e,c,r=l.rstrip('\n').split(' | '); R[same(k,tuple(int(x) for x in t.split('_')[1].split('.')),nodes(n),edges(e),pcopies(c))]=r
    return R
def label(j): return ' | '.join((j[0],'so%d_%s'%(sum(j[1]),'.'.join(map(str,j[1]))),snodes(j[2]),sedges(j[3]),scopies(j[4])))
def job(j):
    k,lam,N,E,sh,O,even,K=j; s=time.time()
    r=loopcharge.check(lam,N,E,sh,K)[0] if k=='loop' else check(lam,N,E,sh,O,even,K); return j,r,time.time()-s
if __name__=='__main__':
    done=read(); J=[j for j in jobs() if same(*j[:5]) not in done]; print(len(done),'done,',len(J),'to do',flush=True)
    J.sort(key=lambda j:sum(x[1] for x in j[2]))
    with Pool(int(sys.argv[1]) if len(sys.argv)>1 else 4) as p, open(FILE,'a') as f:
        for j,r,t in p.imap_unordered(job,J): print(label(j)+' | '+r+', through t^%d'%(2*j[-1]),file=f,flush=True)
    L=sorted(open(FILE))
    with open(FILE,'w') as f: f.write(''.join(L))
    L=[l.rstrip('\n').split(' | ') for l in L]; print(len(L),'quivers:',dict(Counter((l[0],l[-1].split(' (')[0].split(', through')[0]) for l in L)))
