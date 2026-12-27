"""Builds coulomb/so5_to_so11_all_orbits_quivers.tex from quivers.json (the list of quivers) and note.tex.in (the text)."""
import os,sys; H=os.path.dirname(os.path.abspath(__file__)); sys.path.append(os.path.dirname(H))
import paths,quivers
from draw import pic,MACROS,LOOPS
from collections import Counter
R=quivers.load(); T={(r['n'],r['lam']):r for r in R}
def lam_tex(lam,mark=''):
    c=Counter(lam); return '$('+','.join(str(p) if c[p]==1 else '%d^%s'%(p,c[p] if c[p]<10 else '{%d}'%c[p]) for p in sorted(c,reverse=True))+')'+mark+'$'
def ref(l):
    if not l or l=='rule': return l
    w=l.split(); return ', '.join(r'\ct{%s}'%x for x in w[0].split(','))+(' '+' '.join(w[1:]) if len(w)>1 else '')
def fig(r,q,dx,width):
    pos=LOOPS[r['n']] if q['kind']=='loop' else None; br=None
    if q['kind']=='refl':
        a,b=q['ortho']; br=((a,b),r'\mathrm S(\Ort(%d)\times\Ort(%d))'%(2*q['N'][a][1],2*q['N'][b][1]))
    return pic(q['N'],q['E'],q['sh'],bool(q['box']),q.get('ortho',()),dx=dx,width=width,pos=pos,bracket=br)
def copies(q):
    if q['kind']=='third': return ''
    return '' if q['allowed'] in (None,len(q['sh'])) else '%d of %d'%(len(q['sh']),q['allowed'])
FAM=lambda n,lam:lam in ((3,)+(1,)*(n-3),(2,2)+(1,)*(n-4)) and n>=6 and (n,lam)!=(7,(2,2,1,1,1))
SPLIT={}                                                                     # (n,lam): numbers in the appendix
def rows(n):
    o=[]; P=[r for r in R if r['n']==n]; P.sort(key=lambda r:(-r['D'],tuple(-x for x in r['lam']))); skip=set()
    for r in P:
        lam=r['lam']
        if r['same_as']: continue
        L=list(r['quivers']); mark='' if r['special'] else r'\,\ast'; mark+='' if r['normal'] else r'\,\dagger'; names=[lam_tex(lam,mark)]
        if (n,lam)==(8,(5,1,1,1)): names+=[r'$(4^2)^{\rm I}$, $(4^2)^{\rm II}$']
        if (n,lam)==(8,(3,1,1,1,1,1)):
            names+=[r'$(2^4)^{\rm I}$, $(2^4)^{\rm II}$']
        main=L; rest=[]; NUM[n,lam]=L
        if FAM(n,lam): k=max([i for i,q in enumerate(L) if q['lit']]+[0])+1; main,rest=L[:k],L[k:]
        if (n,lam)==(7,(3,2,2)): main,rest=L[:1],[]
        if rest: SPLIT[n,lam]=(names,len(main),rest)
        o.append(r'\addlinespace[2pt]')
        for k,q in enumerate(main):
            left=names[k] if k<len(names) else ''; no=str(k+1) if len(L)>1 else ''
            o.append('%s & %s & %s & %s & %s & %s\\\\'%(left,r['D'] if k==0 else '',no,fig(r,q,1.0,9.0),copies(q),ref(q['lit'])))
        for k in range(len(main),len(names)): o.append('%s & & & & & \\\\'%names[k])
        if rest:
            a,b=len(main)+1,len(L); w='no.\\ %d is'%b if a==b else 'nos.\\ %d and %d are'%(a,b) if b==a+1 else 'nos.\\ %d to %d are'%(a,b)
            o.append(r' & & & \multicolumn{3}{l}{%s in the appendix}\\'%w)
        if (n,lam)==(7,(3,2,2)): o.append(r' & & & \multicolumn{3}{l}{and the other 17 quivers for $(2^4)$ of $\so_8$}\\')
    return '\n'.join(o)
def count(n):
    seen=0
    for r in R:
        if r['n']==n: seen+=len(r['quivers'])
    return seen
WORDN={5:'3 orbits',6:'4 orbits',7:'6 orbits',8:'11 orbits for 9 partitions',9:'12 orbits',10:'15 orbits',11:'20 orbits'}
def table(n):
    return r'''\begin{longtable}{@{}p{2.25cm}@{\ }r@{\quad}r@{\quad}p{9.35cm}@{\ }p{1.25cm}@{\ }p{1.75cm}@{}}
\multicolumn{6}{@{}l}{\normalsize\hd{$\so_{%d}$: %s, %d quivers}}\\*[2pt]\toprule
$\lambda$ & $D$ & no. & quiver & copies & literature\\\midrule\endfirsthead
\toprule $\lambda$ & $D$ & no. & quiver & copies & literature\\\midrule\endhead
\bottomrule\endfoot\bottomrule\endlastfoot
%s
\end{longtable}'''%(n,WORDN[n],count(n),rows(n))
NOTWORD={(6,(2,2,1,1)):['U(1)[1] - U(1) - U(1)[1]','SO(2) - Sp(1)[2] <= Sp(1)[2]',"U(2)'a[2] => U(1)","SO(2)'a[2] - Sp(1)'a => SO(2)"],(6,(3,1,1,1)):['SO(2) - Sp(1) <= SO(4)[2]'],
 (7,(2,2,1,1,1)):["SO(4)'a[2] => Sp(1) - SO(2)"],(8,(2,2,1,1,1,1)):["SO(2)'a - SO(4)'a => Sp(1) - SO(2)",'U(3) =3> U(2)[1]'],(8,(3,1,1,1,1,1)):['SO(2) - Sp(1) - SO(4)[2] - Sp(1) - SO(2)'],
 (9,(2,2,1,1,1,1,1)):["SO(2)'a - Sp(1)'a - SO(4)'a[2] - Sp(1)'a - SO(2)'a"],(10,(2,2,1,1,1,1,1,1)):["SO(2)'a - Sp(1)'a - SO(4)'a {- SO(2)'a} - Sp(1)'a - SO(2)'a","SO(2) - Sp(1) - SO(4) <= Sp(2)'a - SO(2)'a"]}   # see ../words.py
NUM={}                                                                       # (n,lam): list of quivers in the order of the note
def extra():
    from final import text
    by={}
    for (n,lam),L in NOTWORD.items():
        t=[text(q['N'],q['E'],q['sh']) for q in NUM[n,lam]]; no=sorted(t.index(x)+1 for x in L); by.setdefault(n,[]).append('%s %s for %s'%('nos.' if len(no)>1 else 'no.',', '.join(map(str,no)),lam_tex(lam)))
    assert sum(len(L) for L in NOTWORD.values())==12
    return '; '.join(' and '.join(v)+r' of $\so_{%d}$'%n for n,v in sorted(by.items()))
def appendix():
    o=[]
    for (n,lam),(names,k,rest) in sorted(SPLIT.items(),key=lambda x:(x[0][0],-sum(a*a for a in x[0][1]))):
        r=T[n,lam]; o.append(r'\needspace{1.9cm}\hd{$\so_{%d}$, %s} \ ($D=%d$)\nopagebreak\par'%(n,', '.join(names),r['D']))
        for i,q in enumerate(rest):
            assert not q['lit'] and not copies(q); o.append(r'\qi{%d}{%s}'%(k+i+1,fig(r,q,0.95,7.0)))
    return '\n'.join(o)
if __name__=='__main__':
    t=open(os.path.join(H,'note.tex.in')).read(); t=t.replace('%%MACROS%%',MACROS)
    t=t.replace('%%TABLES%%','\n'.join(table(n) for n in range(5,12))).replace('%%APPENDIX%%',appendix()).replace('%%EXTRA%%',extra())

    c={n:count(n) for n in range(5,12)}; f=lambda n,l:len(T[n,l]['quivers']); a=[f(n,(3,)+(1,)*(n-3)) for n in c]; b=[f(n,(2,2)+(1,)*(n-4)) for n in c]
    t=t.replace('%%C1%%',' & '.join(str(c[n]) for n in c)).replace('%%C2%%',' & '.join(map(str,a))).replace('%%C3%%',' & '.join(map(str,b))).replace('%%C4%%',' & '.join(str(c[n]-x-y) for n,x,y in zip(c,a,b)))
    assert sum(c.values())-len(T[7,(3,2,2)]['quivers'])==270 and '%%' not in t.replace('%%%','')
    open(os.path.join(H,'..','..','..','so5_to_so11_all_orbits_quivers.tex'),'w').write(t); print('written',c,sum(c.values()))
