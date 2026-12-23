"""Builds so9_quivers_explained.tex and .pdf.  Drawings, numbers and Table 2 come from the programs one folder up."""
import subprocess,re,os,sys
from math import comb
here=os.path.dirname(os.path.abspath(__file__)); up=os.environ.get('SO9CODE',os.path.join(here,'..')); sys.path.insert(0,up)
from so9_all import *
from jm import special
import nodetypes
os.chdir(here)
import json
_h=hseries; CACHE='series_cache.json'; _c=json.load(open(CACHE)) if os.path.exists(CACHE) else {}
def hseries(t,lam,K):                                                      # exact series of the orbits, kept in a file so that a rebuild is quick
    k='%s%s'%(t,list(lam))
    if len(_c.get(k,[]))<K+1: _c[k]=[int(x) for x in _h(t,lam,K)]; json.dump(_c,open(CACHE,'w'))
    return _c[k][:K+1]
G={'d':lambda r:r'\SO(%d)'%(2*r),'b':lambda r:r'\SO(%d)'%(2*r+1),'c':lambda r:r'\Sp(%d)'%r,'u':lambda r:r'\U(%d)'%r}
def body(nodes,edges,common=(),brace=True):
    s=''
    for i,e in enumerate(edges): s+=(r'\draw (%d,0)--(%d,0);'%(i,i+1) if e=='-' else r'\dbl{%d}{%d}'%((i,i+1) if e=='>' else (i+1,i)))
    for i,(T_,r,f) in enumerate(nodes):
        lab=(r'\Ort(%d)'%(2*r) if i in common else G[T_](r)); s+=r'\nd{%d}{%s}'%(i,lab)
        if f: s+=r'\bx{%d}{%d}'%(i,f)
    if common: a,b_=common; s+=r'\draw[thin] (%d,0.2)--(%d,0.36)--(%d,0.36)--(%d,0.2);\node[font=\scriptsize] at (%s,0.58) {$\mathrm S(\Ort(4)\times\Ort(2))$};'%(a,a,b_,b_,(a+b_)/2)
    return s
def comp(p): return '('+','.join('%d'%x if p.count(x)==1 else '%d^{%d}'%(x,p.count(x)) for x in sorted(set(p),reverse=True))+')'
def Hs(lam,k=4):
    h=list(hseries('so',lam,k-1)); return '$D=%d$, $H=1+%s+\\cdots$'%(dimorb('so',lam)//2,'+'.join('%dt^{%d}'%(h[i],2*i) for i in range(1,k)))
pics={i:body(q,e or o(q),opt.get('common',())) for i,(lam,q,e,opt) in enumerate(TABLE)}
LET={4:'A','A':'B',9:'A',10:'B',11:'C','B':'D',12:'A',13:'B',14:'A',15:'B',16:'C'}
LIT=[(0,r'known \ct{1}, \ct{5}'),(1,r'known, with $\Ort(6)[4]$ at the end \ct{5}'),(2,r'known, with $\Ort(4)$ at the end \ct{5}'),(3,r'drawn in \ct{8}, but this orbit is not discussed'),
 (4,'not found'),('A','not found (Chern--Simons form)'),(5,r'known, with $\Ort(4)[2]$ at the end \ct{5}'),(6,r'known \ct{5}'),(7,r'known \ct{5}'),(8,r'known \ct{5}, \ct{14}'),
 (9,'not found'),(10,r'known \ct{4}, \ct{7}, \ct{9}, \ct{17}'),(11,r'not found; a rewriting of the known affine $F_4$ quiver'),('B','not found (Chern--Simons form)'),
 (12,r'known, with $\Ort(2)$ at the end \ct{5}'),(13,r'known \ct{4}, \ct{7}'),(14,'not found'),(15,'not found'),(16,r'known \ct{2}, \ct{4}, \ct{7}')]
rows=[];prev=None
for i,t in LIT:
    lam=TABLE[i][0] if isinstance(i,int) else {'A':(4,4,1),'B':(2,2,2,2,1)}[i]; D=dimorb('so',lam)//2; new=lam!=prev; prev=lam
    p=pics[i] if isinstance(i,int) else {'A':r'\csA','B':r'\csB'}[i]
    if isinstance(i,int): assert sum(x[1] for x in TABLE[i][1])==D
    rows.append(('$%s$ & %d & '%(comp(lam)+('' if special('so',lam) else r'^{\ast}'),D) if new else ' & & ')+LET.get(i,'')+r' & \qp{%s} & %s\\'%(p,t))
rows.append(r'$(1^9)$ & 0 & & a point, no gauge nodes & \\')
ORB=[(9,),(7,1,1),(5,3,1),(5,2,2),(4,4,1),(5,1,1,1,1),(3,3,3),(3,3,1,1,1),(3,2,2,1,1),(2,2,2,2,1),(3,1,1,1,1,1,1),(2,2,1,1,1,1,1)]
types=[]
for lam in ORB:
    ranks,typ,_=nodetypes.analyse(lam); assert sum(ranks)==dimorb('so',lam)//2
    types.append('$%s$ & '%comp(lam)+' & '.join('--' if not r else '$%s_%d%s$'%('D' if typ[n]=='S' else 'C',r,r'^\circ' if typ[n]=='o' else '') for n,r in zip(range(2,9),ranks)))
nums=[]
for lam in ORB:
    D=dimorb('so',lam)//2; h=list(hseries('so',lam,D+2)); N=[sum((-1)**i*comb(2*D,i)*h[k-i] for i in range(k+1)) for k in range(D+3)]
    assert N[:D+1]==N[:D+1][::-1] and N[D+1:]==[0,0],lam                      # palindromic of degree D
    nums.append('$%s$ & %d & $%s$'%(comp(lam),D,',\\,'.join(map(str,N[:D//2+1]))))
two=lambda L,sep:'\n'.join(x+' & '+y+r'\\' for x,y in zip(L[:6],L[6:]))
s=open('so9_quivers_explained.tex.in').read(); orb=open('orbits.tex.in').read()
for i in pics:
    orb=orb.replace('%%B%d%%'%i,r'\qb{%s}'%pics[i]).replace('%%P%d%%'%i,r'\ql{%s}'%pics[i]).replace('%%H%d%%'%i,Hs(TABLE[i][0]))
assert not re.search(r'%[BPH]\d+%',orb)
s=s.replace('%ROWS%','\n'.join(rows)).replace('%TYPES%',two(types,'')).replace('%NUM%',two(nums,'')).replace('%ORBITS%',orb)
open('so9_quivers_explained.tex','w').write(s)
for i in range(3): r=subprocess.run(['pdflatex','-interaction=nonstopmode','-halt-on-error','so9_quivers_explained.tex'],capture_output=True,text=True)
print('\n'.join(l for l in r.stdout.split('\n') if re.search(r'^!|Overfull|Output written|Undefined|undefined|^l\.\d',l)))
