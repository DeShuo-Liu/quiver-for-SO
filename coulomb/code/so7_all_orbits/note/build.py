"""Writes coulomb/so7_all_orbits_quivers.tex from so7_all_orbits_quivers.tex.in.  Every drawing is generated from the nodes and edges that ../so7_all.py tests, so drawing and check cannot differ."""
import glob,os,re,sys
from math import comb
here=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(here,'..'))
from so7_all import TABLE,MORE,orbit,half,halves
def lab(T,r,o): return {'d':r'\Ort(%d)'%(2*r) if o else r'\SO(%d)'%(2*r),'b':r'\SO(%d)'%(2*r+1),'c':r'\Sp(%d)'%r,'u':r'\U(%d)'%r,'a':r'\U(%d)'%r}[T]
def draw(row,left=(),end=None,flip=False):
    """left: two legs drawn as a fork; end=(node,n): the box of this node is drawn as n flavours at the end of a double edge; flip: draw from the other end"""
    lam,name,q,e,opt=row; com=opt.get('common',()); nb={i:{} for i in range(len(q))}
    for i,j,k in e: nb[i][j]=k; nb[j][i]={'-':'-','=':'=','>':'<','<':'>'}[k]
    rest=[i for i in range(len(q)) if i not in left]
    ends=[i for i in rest if sum(j in rest for j in nb[i])==1]; assert len(ends)==2 or len(rest)==1
    if len(rest)==1: path=rest
    else:
        i=[x for x in ends if (set(left)<=set(nb[x]) if left else x==(max(ends) if flip else min(ends)))][0]; path=[i]
        while len(path)<len(rest): path.append([j for j in nb[path[-1]] if j in rest and j not in path][0])
    x0=0.75 if left else 0; pos={i:x0+n for n,i in enumerate(path)}; s=''
    f=lambda v:('%.2f'%v).rstrip('0').rstrip('.')
    for a,z in zip(path,path[1:]):
        k=nb[a][z]; p,r=f(pos[a]),f(pos[z])
        s+={'-':r'\draw (%s,0)--(%s,0);'%(p,r),'=':r'\draw (%s,0)--(%s,0);\tw{%s}'%(p,r,f((pos[a]+pos[z])/2)),'>':r'\dbl{%s}{%s}'%(p,r),'<':r'\dbl{%s}{%s}'%(r,p)}[k]
    if left:
        c=path[0]; assert all(nb[c][l]=='-' and len(nb[l])==1 for l in left)
        for l,y in zip(left,(0.45,-0.45)): s+=r'\draw (%s,0)--(0,%s);\nl{0}{%s}{%s}'%(f(pos[c]),y,y,lab(q[l][0],q[l][1],False))
    for i in path:
        T,r,fl=q[i]
        if T=='a': assert not fl; s+=r'\lp{%s}'%f(pos[i])
        s+=r'\nd{%s}{%s}'%(f(pos[i]),lab(T,r,i in com))
        if fl and not (end and end[0]==i): s+=r'\bx{%s}{%d}'%(f(pos[i]),fl)
    if end:
        i,n=end; assert i==path[-1] and q[i][2]==2*n and all(z[i]==0 or z[i]==1 for z in opt['shifts']) and any(z[i] for z in opt['shifts']); s+=r'\dbl{%s}{%s}\fx{%s}{%d}'%(f(pos[i]),f(pos[i]+0.86),f(pos[i]+0.93),n)
    return (r'\qq{%s}' if left else r'\qp{%s}')%s
R={(r[0],r[1]):r for r in TABLE}
main=[  # orbit as printed, D, rho, row, layout, fluxes, literature
 (r'$(7)$',9,'(1^6)',R[(7,),'chain'],{},r'$\Z^9$',r'known \ct{1}, \ct{2}'),
 (r'$(5,1^2)$',8,'(2,1^4)',R[(5,1,1),'chain'],{},r'$\Z^8$',r'known \ct{1}'),
 ('','','(2^2,1^2)',R[(5,1,1),'chain with O(4)'],{},r'$\Z^8$',r'known \ct{1}, \ct{2}'),
 (r'$(3^2,1)$',7,'(2^3)',R[(3,3,1),'chain'],{},r'$\Z^7$',r'known \ct{1}, \ct{2}'),
 ('','',None,R[(3,3,1),'unitary, one double line'],{},r'$\Z^7$',r'known \ct{4}'),
 (r'$(3,2^2)\,\dagger$',6,'(3^2)',R[(3,2,2),'chain'],{},r'$\Z^6$',r'known \ct{1}'),
 (r'$(3,1^4)$',5,'(4,1^2)',R[(3,1,1,1,1),'chain'],{},r'$\Z^5$',r'known \ct{1}'),
 ('','','(4,2)',R[(3,1,1,1,1),'chain with O(2)'],{},r'$\Z^5$',r'known \ct{1}, \ct{2}'),
 ('','',None,R[(3,1,1,1,1),'B3 shape'],{},r'$\Z^5$',r'known \ct{3}'),
 (r'$(2^2,1^3)\,\ast$',4,None,R[(2,2,1,1,1),'b_n chain'],{},r'$\Z^2\times\hf\Z\times\Z$','not found'),
 ('','',None,R[(2,2,1,1,1),'B3 shape'],{},r'$\Z^4$',r'known \ct{3}'),
]
def nh(row): return [[i for i,z in enumerate(s) if z] for s in row[4].get('shifts',[()])[1:]]
M={n:[r for r in MORE if r[0]==n] for n in ((2,2,1,1,1),(3,1,1,1,1),(3,2,2))}
A,B=M[(2,2,1,1,1)],M[(3,1,1,1,1)]; C=[r for r in M[(3,2,2)] if r[1].startswith('new')]; assert (len(A),len(B),len(C),len(M[(3,2,2)]))==(2,9,6,18)
nf='not found'
more={'A':[(A[0],dict(left=(1,2)),'the first three nodes',[[0,1,2]],r'known \ct{5}, \ct{6}'),
  (A[1],dict(end=(2,1)),r'$\SO(4)$',[[2]],nf)],
 'B':[(B[0],{},'--',[],r'known \ct{7}, \ct{8}'),
  (B[1],{},r'$\U(2)$ and the first $\Sp(1)$',[[0,1]],nf),
  (B[2],dict(left=(1,2)),r'all except the last $\SO(2)$',[[0,1,2,3]],nf),
  (B[3],dict(left=(1,2)),'the first three nodes',[[0,1,2]],nf),
  (B[4],{},r'$\U(2)$ and the first $\Sp(1)$',[[1,2]],nf),
  (B[7],dict(left=(1,2),end=(3,2)),'all nodes',[[0,1,2,3]],r'known \ct{7}, \ct{8}'),
  (B[5],{},r'the two $\Sp(1)$ without box',[[2,3]],nf),
  (B[8],dict(end=(0,2),flip=True),r'$\SO(4)$ and the $\Sp(1)$ on its right',[[0,1]],nf),
  (B[6],{},r'left $\Sp(1)$ $|$ right $\Sp(1)$, $\SO(2)$',[[1],[3,4],[1,3,4]],nf)],
 'C':[(C[0],dict(end=(0,1),flip=True),'all nodes',[[0,1,2]],nf),
  (C[1],{},r'the first three nodes',[[0,1,2]],nf),
  (C[2],{},r'the first three nodes',[[0,1,2]],nf),
  (C[3],dict(left=(1,2)),r'first three nodes $|$ last two nodes',[[0,1,2],[4,5],[0,1,2,4,5]],nf),
  (C[4],{},r'left $\Sp(1)$ $|$ right $\Sp(1)$, $\U(2)$',[[1],[3,4],[1,3,4]],nf),
  (C[5],{},r'first two nodes $|$ fourth node',[[0,1],[3],[0,1,3]],nf)]}
for L in more.values():
    for r,lay,t,w,lit in L: assert nh(r)==w or (not w and nh(r)==[]),(r,nh(r),w)
def t1():
    out=[]
    for a,D,rho,r,lay,fl,lit in main: out.append('%s & %s & %s & %s & %s & %s\\\\'%(a,D,('--' if a.startswith('$(2^2') else '') if rho is None else '$%s$'%rho,draw(r,**lay),fl,lit))
    return '\n'.join(out)
def t2(L,a,D): return '\n'.join('%s & %s & %s & %s & %s\\\\'%(a if i==0 else '',D if i==0 else '',draw(r,**lay),t,lit) for i,(r,lay,t,w,lit) in enumerate(L))
def ser(lam,K):
    D,n=orbit(lam); h=[sum(n[j]*comb(2*D-1+k-j,k-j) for j in range(min(k,D)+1)) for k in range(K+1)]
    return '1'+''.join('+%dt^{%d}'%(v,2*k) for k,v in enumerate(h) if k)+r'+\cdots'
def num(lam):
    D,n=orbit(lam); p=0; m=n[:]
    while sum((-1)**i*v for i,v in enumerate(m))==0:
        q=[];r=0
        for v in m[:-1]: r=v-r; q.append(r)
        m=q; p+=1
    s='+'.join(('' if v==1 and i else str(v))+('x^{%d}'%i if i>1 else 'x' if i else '') for i,v in enumerate(m) if v).replace('+-','-')
    return ('(1+x)'+('^{%d}'%p if p>1 else '') if p else '')+('('+s+')' if p else s)
NAMES=[(r'$(7)$',(7,)),(r'$(5,1^2)$',(5,1,1)),(r'$(3^2,1)$',(3,3,1)),(r'$(3,2^2)\,\dagger$',(3,2,2)),(r'$(3,1^4)$',(3,1,1,1,1)),(r'$(2^2,1^3)\,\ast$',(2,2,1,1,1))]
ts='\n'.join(r'%s & %d & $%s$ & $%s$\\'%(a,orbit(l)[0],num(l),ser(l,4)) for a,l in NAMES)
tex=open(os.path.join(here,'so7_all_orbits_quivers.tex.in')).read()
for k,v in dict(MAIN=t1(),MOREA=t2(more['A'],r'$(2^2,1^3)\,\ast$',4),MOREB=t2(more['B'],r'$(3,1^4)$',5),MOREC=t2(more['C'],r'$(3,2^2)\,\dagger$',6),SERIES=ts).items():
    assert tex.count('@@%s@@'%k)==1; tex=tex.replace('@@%s@@'%k,v)
def fine(D):
    """number of trees that the second search tested with finer fluxes, from the last lines of its logs"""
    n=[int(re.search(r'tested (\d+)',open(f).read().splitlines()[-1])[1]) for f in glob.glob(os.path.join(FF,'logs','%d_*.txt'%D))]; assert n; return format(sum(n),',')
FF=os.path.join(here,'..','..','fine_fluxes'); res=[l for l in open(os.path.join(FF,'hits.txt')) if l.startswith('   so7')]
assert len(res)==5 and all('fails at t^8' in l for l in res) and 'Not in the lists of the first search: none' in open(os.path.join(FF,'hits.txt')).read()       # as the note says
for D in range(4,10): tex=tex.replace('@@F%d@@'%D,fine(D))
assert '@@' not in tex; open(os.path.join(here,'..','..','..','so7_all_orbits_quivers.tex'),'w').write(tex)
