"""Writes coulomb/so8_all_orbits_quivers.tex from so8_all_orbits_quivers.tex.in.  Every drawing is generated from the nodes and edges that ../so8_all.py tests, so drawing and check cannot differ."""
import glob,os,re,sys
here=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(here,'..'))
from so8_all import TABLE,MORE,orbit
from so8_fine import FINE
def lab(T,r,o): return {'d':r'\Ort(%d)'%(2*r) if o else r'\SO(%d)'%(2*r),'b':r'\SO(%d)'%(2*r+1),'c':r'\Sp(%d)'%r,'u':r'\U(%d)'%r,'a':r'\U(%d)'%r}[T]
def draw(row,left=(),right=(),end=None,flip=False):
    """left/right: two legs drawn as a fork; end=(node,f): the box of this node is drawn as a flavour f at the end of a double edge; flip: draw from the other end"""
    lam,name,q,e,opt=row; com=opt.get('common',()); nb={i:{} for i in range(len(q))}
    for i,j,k in e: nb[i][j]=k; nb[j][i]={'-':'-','=':'=','>':'<','<':'>','>>':'<<','<<':'>>'}[k]
    rest=[i for i in range(len(q)) if i not in left and i not in right]
    if len(rest)==1: path=rest
    else:
        ends=[i for i in rest if sum(j in rest for j in nb[i])==1]; assert len(ends)==2
        i=[x for x in ends if (set(left)<=set(nb[x]) if left else x==(max(ends) if flip else min(ends)))][0]; path=[i]
        while len(path)<len(rest): path.append([j for j in nb[path[-1]] if j in rest and j not in path][0])
    x0=0.75 if left else 0; pos={i:x0+n for n,i in enumerate(path)}; s=''
    f=lambda v:('%.2f'%v).rstrip('0').rstrip('.')
    for a,z in zip(path,path[1:]):
        k=nb[a][z]; p,r=f(pos[a]),f(pos[z])
        s+={'-':r'\draw (%s,0)--(%s,0);'%(p,r),'=':r'\draw (%s,0)--(%s,0);\tw{%s}'%(p,r,f((pos[a]+pos[z])/2)),'>':r'\dbl{%s}{%s}'%(p,r),'<':r'\dbl{%s}{%s}'%(r,p),'>>':r'\tpl{%s}{%s}'%(p,r),'<<':r'\tpl{%s}{%s}'%(r,p)}[k]
    for side,legs in ((-1,left),(1,right)):
        if legs:
            c=path[0] if side<0 else path[-1]; assert all(nb[c][l]=='-' and len(nb[l])==1 for l in legs)
            for l,y in zip(legs,(0.45,-0.45)):
                p=pos[c]+0.75*side; s+=r'\draw (%s,0)--(%s,%s);\%s{%s}{%s}{%s}'%(f(pos[c]),f(p),y,'nl' if side<0 else 'nr',f(p),y,lab(q[l][0],q[l][1],False))
    for i in path:
        T,r,fl=q[i]
        if T=='a': assert not fl; s+=r'\lp{%s}'%f(pos[i])
        s+=r'\nd{%s}{%s}'%(f(pos[i]),lab(T,r,i in com))
        if fl and not (end and end[0]==i): s+=r'\bx{%s}{%d}'%(f(pos[i]),fl)
    if end:
        i,n=end; assert i==path[-1] and q[i][2]==2*n; s+=r'\dbl{%s}{%s}\fx{%s}{%d}'%(f(pos[i]),f(pos[i]+0.86),f(pos[i]+0.93),n)
    if len(com)==2: s+=r'\draw[thin] (%s,0.2)--(%s,0.36)--(%s,0.36)--(%s,0.2);\node[font=\scriptsize] at (%s,0.58) {$\mathrm S(\Ort(4)\times\Ort(2))$};'%(pos[com[0]],pos[com[0]],pos[com[1]],pos[com[1]],(pos[com[0]]+pos[com[1]])/2)
    return (r'\qq{%s}' if left or right or len(com)==2 else r'\qp{%s}')%s
R={(r[0],r[1]):r for r in TABLE}
main=[  # orbit as printed, key, layout, rho, fluxes, literature
 (r'$(7,1)$',12,'(1^8)',R[(7,1),'chain'],{},r'$\Z^{12}$',r'known \ct{1}, \ct{4}'),
 (r'$(5,3)$',11,'(2^2,1^4)',R[(5,3),'chain'],{},r'$\Z^{11}$',r'known \ct{4}'),
 (r'$(5,1^3)$',10,'(3,1^5)',R[(5,1,1,1),'chain'],{},r'$\Z^{10}$',r'known \ct{4}'),
 (r'$(4^2)^{\rm I}$, $(4^2)^{\rm II}$',10,'(2^4)',R[(4,4),'chain'],{},r'$\Z^{10}$',r'known \ct{4}'),
 (r'$(3^2,1^2)$',9,'(3,2^2,1)',R[(3,3,1,1),'chain'],{},r'$\Z^9$',r'known \ct{2}'),
 ('','','(3^2,1^2)',R[(3,3,1,1),'chain with O(4)'],{},r'$\Z^9$',r'known \ct{2}, \ct{4}'),
 (r'$(3,2^2,1)\,\ast$ \ A',8,None,R[(3,2,2,1),'chain, S(O(4)xO(2))'],{},r'$\Z^8$ (a)','not found'),
 (r'\phantom{$(3,2^2,1)\,\ast$} \ B','',None,R[(3,2,2,1),'double edges'],{},r'$\Z^8\cup(\Z^8+s)$ (b)','not found'),
 (r'$(3,1^5)$',6,'(5,1^3)',R[(3,1,1,1,1,1),'chain'],{},r'$\Z^6$',r'known \ct{4}'),
 (r'$(2^4)^{\rm I}$, $(2^4)^{\rm II}$',6,'(4^2)',R[(2,2,2,2),'chain'],{},r'$\Z^6$',r'known \ct{2}, \ct{4}'),
 (r'\quad and $(3,1^5)$','',None,R[(2,2,2,2),'D4 shape'],dict(left=(2,3)),r'$\Z^6$',r'known \ct{3}'),
 (r'$(2^2,1^4)$',5,'(5,3)',R[(2,2,1,1,1,1),'chain'],{},r'$\Z^5$',r'known \ct{4}'),
 ('','',None,R[(2,2,1,1,1,1),'D4 shape'],dict(left=(2,3)),r'$\Z^5$',r'known \ct{3}'),
]
def nodes_half(row):
    """the nodes with half-odd fluxes, for every copy after the integer one"""
    return [[i for i,z in enumerate(s) if z] for s in row[4]['shifts'][1:]]
M5=[r for r in MORE if r[0]==(2,2,1,1,1,1)]; M6=[r for r in MORE if r[0]==(2,2,2,2)]
more5=[(M5[0],dict(left=(1,2),right=(3,4)),'all nodes',r'known \ct{6}, \ct{7}'),
 (M5[1],{},r'$\SO(4)$ and the left $\SO(2)$',r'known \ct{7}'),
 (M5[2],dict(left=(1,2)),r'the first three nodes','not found'),
 (M5[3],{},r'$\U(2)$ and $\Sp(1)$',r'known \ct{7}'),
 (M5[4],dict(end=(2,1)),r'both $\U(2)$',r'known \ct{7}')]
more6=[(M6[0],dict(left=(1,2),right=(4,5)),'all nodes',r'known \ct{8}'),
 (M6[1],dict(left=(1,2)),'the first three nodes','not found'),
 (M6[2],dict(left=(1,2)),r'all except the last $\Sp(1)$','not found'),
 (M6[3],{},r'the left $\Sp(1)$ and $\SO(4)$','not found'),
 (M6[4],{},r'$\U(2)$ and the left $\Sp(1)$','not found'),
 (M6[8],dict(end=(3,2)),r'both $\U(2)$ and $\Sp(1)$','not found'),
 (M6[5],dict(left=(1,2)),'the first four nodes','not found'),
 (M6[6],{},r'$\U(2)$ and both $\Sp(1)$','not found'),
 (M6[7],{},r'the two $\Sp(1)$ without box','not found'),
 (M6[10],dict(end=(0,1),flip=True),'all nodes','not found'),
 (M6[11],{},'the first three nodes','not found'),
 (M6[12],{},'the first three nodes','not found'),
 (M6[13],dict(left=(1,2)),r'first three nodes $|$ last two nodes','not found'),
 (M6[14],{},r'left $\Sp(1)$ $|$ right $\Sp(1)$, $\U(2)$','not found'),
 (M6[15],{},r'first two nodes $|$ fourth node','not found'),
 (M6[9],{},r'the two $\Sp(1)$ without box','not found')]
want=[[[0,1,2,3,4]],[[0,1]],[[0,1,2]],[[1,2]],[[1,2]]]; assert len(M5)==5 and [nodes_half(r[0]) for r in more5]==want
more5.append((FINE,{},r'none, but $\U(3)$ in $\Z\pm\tfrac13$',r'known \ct{9}'))
want=[[[0,1,2,3,4,5]],[[0,1,2]],[[0,1,2,3]],[[1,2]],[[1,2]],[[1,2,3]],[[0,1,2,3]],[[1,2,3]],[[2,3]],
 [[0,1,2]],[[0,1,2]],[[0,1,2]],[[0,1,2],[4,5],[0,1,2,4,5]],[[1],[3,4],[1,3,4]],[[0,1],[3],[0,1,3]],[[3,4]]]; assert len(M6)==16 and [nodes_half(r[0]) for r in more6]==want
t1='\n'.join('%s & %s & %s & %s & %s & %s\\\\%s'%(a,D,'' if rho is None and a.startswith(r'\quad') or (rho is None and not a) else ('--' if rho is None else '$%s$'%rho),draw(r,**lay),fl,lit,'') for i,(a,D,rho,r,lay,fl,lit) in enumerate(main))
t1=t1.replace('[0pt]','')
def t2(L,a,D): return '\n'.join('%s & %s & %s & %s & %s\\\\'%(a if i==0 else '',D if i==0 else '',draw(r,**lay),w,lit) for i,(r,lay,w,lit) in enumerate(L))
def ser(lam,K=4):
    D,n=orbit(lam); h=[1]+[0]*K
    from math import comb
    h=[sum(n[j]*comb(2*D-1+k-j,k-j) for j in range(min(k,D)+1)) for k in range(K+1)]
    return '1'+''.join('+%dt^{%d}'%(v,2*k) for k,v in enumerate(h) if k)+r'+\cdots'
def num(lam):
    D,n=orbit(lam); p=0; m=n[:]
    while sum((-1)**i*v for i,v in enumerate(m))==0:
        q=[];r=0
        for v in m[:-1]: r=v-r; q.append(r)
        m=q; p+=1
    s='+'.join(('' if v==1 and i else str(v))+('x^{%d}'%i if i>1 else 'x' if i else '') for i,v in enumerate(m) if v)
    return ('(1+x)'+('^{%d}'%p if p>1 else '') if p else '')+('('+s+')' if p else s)
NAMES=[(r'$(7,1)$',(7,1)),(r'$(5,3)$',(5,3)),(r'$(5,1^3)$ and $(4^2)^{\rm I,II}$',(4,4)),(r'$(3^2,1^2)$',(3,3,1,1)),(r'$(3,2^2,1)\,\ast$',(3,2,2,1)),(r'$(3,1^5)$ and $(2^4)^{\rm I,II}$',(2,2,2,2)),(r'$(2^2,1^4)$',(2,2,1,1,1,1))]
assert orbit((5,1,1,1))==orbit((4,4)) and orbit((3,1,1,1,1,1))==orbit((2,2,2,2))
ts='\n'.join(r'%s & %d & $%s$ & $%s$\\'%(a,orbit(l)[0],num(l),ser(l,3)) for a,l in NAMES)
def fine(D):
    """number of trees that the second search tested with finer fluxes, from the last lines of its logs"""
    n=[int(re.search(r'tested (\d+)',open(f).read().splitlines()[-1])[1]) for f in glob.glob(os.path.join(FF,'logs','%d_*.txt'%D))]; assert n; return format(sum(n),',')
FF=os.path.join(here,'..','..','fine_fluxes'); res=[l for l in open(os.path.join(FF,'hits.txt')) if l.startswith('   so8') and 'EQUAL' in l]
bad=[l for l in open(os.path.join(FF,'hits.txt')) if l.startswith('   so8') and 'EQUAL' not in l]; assert len(bad)==3 and all('fails at t^8' in l for l in bad)
assert len(res)==2 and all('so8 2.2.1.1.1.1  U(3) =3> ' in l for l in res) and 'Not in the lists of the first search: none' in open(os.path.join(FF,'hits.txt')).read()  # as the note says
tex=open(os.path.join(here,'so8_all_orbits_quivers.tex.in')).read().replace('@@MAIN@@',t1).replace('@@MOREA@@',t2(more5,r'$(2^2,1^4)$',5)).replace('@@MOREB@@',t2(more6,r'\begin{tabular}[c]{@{}l@{}}$(3,1^5)$,\\$(2^4)^{\rm I}$,\\$(2^4)^{\rm II}$\end{tabular}',6)).replace('@@SERIES@@',ts)
for D in (5,6,8,9,10,11,12): tex=tex.replace('@@F%d@@'%D,fine(D))
assert '@@' not in tex; open(os.path.join(here,'..','..','..','so8_all_orbits_quivers.tex'),'w').write(tex)
