"""python side of gq: quivers as (nodes, edges) with nodes 'd2[4]' strings or tuples (T,r,f,loop) and edges (i,j,a,b,m)"""
import subprocess,os,json,re
from itertools import product
H=os.path.dirname(os.path.abspath(__file__)); P=(1<<61)-1; inv=lambda y:pow(y,P-2,P)
V1,V2,MM=[int(x) for x in subprocess.run([H+'/gq','points'],capture_output=True,text=True).stdout.split()]
NS=json.load(open(H+'/../../numerators.json')); SONUM=json.load(open(H+'/../../../so5_to_so11_all_orbits/numerators.json'))
for k,v in SONUM.items(): NS['so%d_%s'%(sum(map(int,k.split('.'))),k)]=v
_o={}
COV={}                # double covers (cov4.json, cov5.json): name sp4_4.2.2~01 and so on
for _f in ('cov3','cov4','cov5'):
    _f=H+'/covers/%s.json'%_f
    if os.path.exists(_f): COV.update(json.load(open(_f)))
for _f in ('covodd3','covodd4','covodd5','cov22'):      # double covers with odd representations (names sp3_6~c0): 'series' holds the even powers of t only
    _f=H+'/covers/%s.json'%_f
    if os.path.exists(_f):
        for _k,_v in json.load(open(_f)).items(): COV[_k]=dict(_v,series=_v['tseries'][::2])
CI={}                 # complete intersections: name -> (degrees of the generators, degrees of the relations) in t, codimension-two types, rank
def orbs(name):
    if name in COV: return tuple(COV[name]['points'])
    if name in CI and name not in _o:
        r=[]
        for v in (V1,V2):
            t=pow(v,MM//2,P); y=1
            for d in CI[name][1]: y=y*(1-pow(t,d,P))%P
            for d in CI[name][0]: y=y*inv((1-pow(t,d,P))%P)%P
            r.append(y)
        _o[name]=tuple(r)
    if name not in _o:
        D,n=NS[name]; r=[]
        for v in (V1,V2): x=pow(v,MM,P); r.append(sum(y*pow(x,i,P) for i,y in enumerate(n))%P*inv(pow(1-x,2*D,P))%P)
        _o[name]=tuple(r)
    return _o[name]
def node(s):
    if not isinstance(s,str): return tuple(s)+(0,)*(4-len(s))
    m=re.match(r'([dbcu])(\d+)(a?)(?:\[(\d+)\])?$',s); return (m[1],int(m[2]),int(m[4] or 0),1 if m[3] else 0)
EK={'-':(1,1,1),'=':(1,1,2),'>':(2,1,1),'<':(1,2,1),'>>':(3,1,1),'<<':(1,3,1),'3-':(1,1,3),'4-':(1,1,4),'2>':(2,1,2),'2<':(1,2,2),'4>':(4,1,1),'<4':(1,4,1)}
def edge(e):
    if isinstance(e,str):
        m=re.match(r'(\d+)(\D.*?|\d-|\d>|\d<)(\d+)$',e); return None
    if len(e)==5: return e
    i,j,k=e; return (i,j)+EK[k]
def line(i,N,E,sh,Q=2):
    N=[node(x) for x in N]; E=[edge(e) for e in E]
    return '%s|%s|%s|%d|%s'%(i,','.join('%s %d %d %d'%n for n in N),','.join('%d %d %d %d %d'%tuple(e) for e in E),Q,';'.join(' '.join(map(str,s)) for s in sh))
def ev(jobs):
    """jobs (N,E,shifts,Q) -> list of lists of (v1,v2) or str"""
    p=subprocess.run([H+'/gq','eval'],input='\n'.join(line(i,*j) for i,j in enumerate(jobs))+'\n',capture_output=True,text=True); assert p.returncode==0,p.stderr
    out=[]
    for l in p.stdout.splitlines():
        out.append([tuple(int(y) for y in w.split(',')) if ',' in w else w for w in l.split(' :')[1].split()])
    return out
def ser(jobs,K=4,U=2):
    p=subprocess.run([H+'/gq','ser',str(K),str(U)],input='\n'.join(line(i,*j) for i,j in enumerate(jobs))+'\n',capture_output=True,text=True); assert p.returncode==0,p.stderr
    out=[]
    for l in p.stdout.splitlines(): out.append([[int(y) for y in w.split(',')] if ',' in w else w for w in l.split(' :')[1].split()])
    return out
def tseries(name,K):
    """series in t through t^K of a complete intersection"""
    s=[1]+[0]*K
    for d in CI[name][1]:
        for i in range(K,d-1,-1): s[i]-=s[i-d]
    for d in CI[name][0]:
        for i in range(d,K+1): s[i]+=s[i-d]
    return s
def series(name,K):
    from math import comb
    if name in CI: return tseries(name,2*K)[::2]
    if name in COV: assert K<=4; return COV[name]['series'][:K+1]
    D,n=NS[name]; return [sum(n[j]*comb(2*D-1+k-j,k-j) for j in range(min(k,D)+1)) for k in range(K+1)]
def match(N,E,shifts,Q=2,names=None,verbose=True):
    """all sub-sums of copies that agree with a known orbit"""
    from itertools import combinations
    r=ev([(N,E,shifts,Q)])[0]; res=[]; names=names or list(NS); d={orbs(w):w for w in names}
    ok=[i for i,x in enumerate(r) if not isinstance(x,str)]
    for k in range(1,len(ok)+1):
        for g in combinations(ok,k):
            v=tuple(sum(r[x][i] for x in g)%P for i in (0,1))
            for w in names:
                if orbs(w)==v: res.append((w,g))
    return res,[x if isinstance(x,str) else 'ok' for x in r]

def sl2(g,lam):
    """degrees (in t) of the slice at the orbit lam of sp or so: dimensions of the sl2 representations in g; relations: the Casimirs"""
    from collections import Counter
    c=Counter()                                   # multiplicity of the irreducible of dimension d
    L=list(lam)
    for i in range(len(L)):
        for j in range(i,len(L)):
            a,b=L[i],L[j]; ds=[a+b-1-2*k for k in range(min(a,b))]
            if i<j:
                for d in ds: c[d]+=1
            else:                                 # sp: symmetric square, so: antisymmetric square of the a-dimensional representation
                for k,d in enumerate(ds):
                    if (k%2==0)==(g=='sp'): c[d]+=1
    return sorted(d+1 for d in c.elements())      # x^{(d-1)/2+1} = t^{d+1}
def reg_slice(g,lam,name=None):
    """slice at lam in the nilpotent cone of sp or so, linear relations removed"""
    n=sum(lam)//2; gens=sl2(g,lam); rel=[4*k for k in range(1,n+1)] if g=='sp' or sum(lam)%2 else [4*k for k in range(1,n)]+[2*n]
    for r in list(rel):
        if r in gens: gens.remove(r); rel.remove(r)
    name=name or 'N%s%d_S%s'%(g,n,'.'.join(map(str,lam))); CI[name]=(gens,rel)
    return name
