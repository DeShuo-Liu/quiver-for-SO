"""Builds sp3_to_sp5_all_orbits_quivers.tex from quivers.json (the list of quivers), bounds.json (the searches) and note.tex.in (the text).  usage: python3 build.py output.tex"""
import os,sys,json; H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H,os.path.dirname(H)]
import quivers
from draw import pic,MACROS
from collections import Counter
R=quivers.load(); T={r['lam']:r for r in R}
def lam_tex(lam,mark=''):
    c=Counter(lam); return '$('+','.join(str(p) if c[p]==1 else '%d^%s'%(p,c[p] if c[p]<10 else '{%d}'%c[p]) for p in sorted(c,reverse=True))+')'+mark+'$'
def ref(l): return ', '.join(r'\ct{%s}'%x for x in l.split(',')) if l else ''
def fig(q,dx=1.0,width=9.4):
    pos={i:tuple(p) for i,p in enumerate(q['pos'])} if q['pos'] else None; ex=None
    if q['kind']=='exchange': a,b=q['paths'][0]; ex=(q['pos'][a][0]+q['pos'][b][0])/2
    return pic(q['N'],q['E'],q['sh'],dx=dx,width=width,pos=pos,exchange=ex)
def copies(q): return '' if q['allowed']==len(q['sh']) else '%d of %d'%(len(q['sh']),q['allowed'])
def mark(r): return ('' if r['special'] else r'\,\ast')+('' if r['normal'] else r'\,\dagger')
def rows(n):
    o=[]; none=[]
    for r in [r for r in R if r['n']==n]:
        L=r['quivers']
        if not L: none.append(lam_tex(r['lam'],mark(r))+r'\,{\footnotesize[%d]}'%r['D']); continue
        o.append(r'\addlinespace[2pt]')
        for k,q in enumerate(L):
            o.append('%s & %s & %s & %s & %s & %s\\\\'%(lam_tex(r['lam'],mark(r)) if k==0 else '',r['D'] if k==0 else '',str(k+1) if len(L)>1 else '',fig(q),copies(q),ref(q['lit']))+('*' if k<len(L)-1 else ''))
    return '\n'.join(o),none
def count(n): return sum(q['kind']!='exchange' for r in R if r['n']==n for q in r['quivers'])
def table(n):
    t,none=rows(n); k=sum(1 for r in R if r['n']==n)
    return r'''\begin{longtable}{@{}p{1.75cm}@{\ }r@{\quad}r@{\quad}p{9.75cm}@{\ }p{1.1cm}@{\ }p{1.45cm}@{}}
\multicolumn{6}{@{}l}{\normalsize\hd{$\spa_{%d}$: %d quivers for %s of the %d orbits%s}}\\*[2pt]\toprule
$\lambda$ & $D$ & no. & quiver & copies & literature\\\midrule\endfirsthead
\toprule $\lambda$ & $D$ & no. & quiver & copies & literature\\\midrule\endhead
\bottomrule\endfoot\bottomrule\endlastfoot
%s
\end{longtable}
\vspace{-4pt}\hd{No quiver found} ($D$ in brackets): %s.\par\vspace{4pt}'''%(n,count(n),{3:'6',4:'7',5:'6'}[n],k,{4:', and a $\\mathbb{Z}_2$ quotient for one more'}.get(n,''),t,', '.join(none))
def left(S): return sorted({lam_tex(eval(l)) for k,v in S['left'] for l,w in v},reverse=True)
def und(L): return L[0] if len(L)==1 else ', '.join(L[:-1])+' and '+L[-1]
def EXC(S): L=left(S); return '' if not L else r'. The search is not finished for '+und(L)
WORD={2:'two',3:'three',4:'four',5:'five',6:'six',7:'seven',8:'eight',9:'nine'}
def TOT(S):
    n=S['t0']; L=left(S)
    return r'These are about %s quivers. At most %s of them agree with the closure or one of its covers through $t^4$ and %s through $t^8$, but to all orders only two kinds agree: the ring for the double cover of $(4,2,1^4)$ shown below, and the chain for $(2n)$ with the wrong symmetry (section~1).%s'%('%.1f billion'%(n/1e9) if n>=1e9 else '%d million'%round(n/1e6),'{:,}'.format(S['t4']).replace(',',r'\,'),WORD[S['t8']],'' if not L else ' The search is not finished for '+und(L)+'.')
def big(n): return '%.1f billion'%(n/1e9) if n>=1e9 else '%d million'%round(n/1e6) if n>=1e7 else '%.1f million'%(n/1e6) if n>=1e6 else '%d'%int(float('%.2g'%n))
def FOLDS(S):
    """text on the search among the foldings: totals and what is not finished, for the orbits without a quiver"""
    f={r['lam']:S['fold'][str(r['lam'])] for r in R if not r['quivers']}; N=S['foldn']; op=lambda l,ks:any(f[l][k][1]<f[l][k][0] for k in ks if k in f[l]); no=[l for l in f if op(l,('sp','up'))]; sl=[l for l in f if op(l,('sl',))]
    t='I tested all foldings of these quivers that are trees, with the same nodes and without a bound on the over-balance, in total about %s for the 23 orbits. None of them fits.'%big(N)
    if S.get('near'):
        lam=lambda k:lam_tex(tuple(int(x) for x in k.split('_')[1].split('~')[0].split('.'))); w=dict(WORD); w[1]='one'
        t+=' The closest ones, %s, agree through $t^8$ and differ at $t^{10}$.'%und(['%s for %s%s'%(w[n],'a cover of ' if '~' in k else '',lam(k)) for k,n in sorted(S['near'].items())])
    if sl: t+=' For the orbits marked $\\circ$ in the table, the search with the data of one or two $\\mathfrak{sl}_{10}$ orbits is not finished. No quiver of $\\U(r)$ nodes only has these data.'
    if no: t+=' The search with the data of the $\\spa$ orbits is not finished for '+und([lam_tex(l) for l in no])+'.'
    return t+' All 14 quivers of section~3 with double edges for orbits other than $(2,1^{2n-2})$ are such foldings, and the same search finds them again.'
def STRONG(S):
    f={r['lam']:S['fold'][str(r['lam'])] for r in R if not r['quivers']}; L=[lam_tex(l) for l in f if any(x[1]<x[0] for x in f[l].values())]
    return 'Of the quivers with double edges I tested %s, and others up to a bound (section~5).'%('all trees that are foldings of larger quivers with such data' if not L else 'the trees that are foldings of larger quivers with such data, all of them except for '+und(L))
if __name__=='__main__':
    t=open(os.path.join(H,'note.tex.in')).read().replace('%%MACROS%%',MACROS)
    c=[count(n) for n in (3,4,5)]; assert sum(c)==32
    t=t.replace('%%TABLES%%','\n'.join(table(n) for n in (3,4,5))).replace('%%COUNTS%%',' & '.join(map(str,c+[sum(c)])))
    # double covers: drawings
    from quivers import nodes,edges
    ring=pic(nodes('c1 d3 c2 d2 c1 c1 d1 c1 d2 c2'),edges('0-1 1-2 2-3 3-4 4=5 5-6 5=7 7-8 8-9 9-1'),[(0,)*10,(1,)*10],pos=dict(enumerate([(0,0),(1,0),(2,.42),(3,.42),(4,.42),(5,0),(6,0),(4,-.42),(3,-.42),(2,-.42)])))
    e6=pic(nodes('d2[2] c2 d3 c1 c2 d2[2]'),edges('0-1 1-2 2-3 2-4 4-5'),[(0,)*6],pos=dict(enumerate([(0,0),(1,0),(2,0),(2,0.62),(3,0),(4,0)])))
    t=t.replace('%%COVERS%%',r'\begin{tabular}{@{}cc@{}}'+ring+r'&\quad '+e6+r'\\ $(4,2,1^4)$ of $\spa_5$&\quad $(4,2,1^2)$ of $\spa_4$\end{tabular}')
    t=t.replace('%%PARTIAL%%','Twenty-one'); assert sum(len(q['sh'])<q['allowed'] for r in R for q in r['quivers'])==21
    from exhaustive import tex; S=json.load(open(os.path.join(H,'searches.json'))); t=t.replace('%%EXHAUSTIVE%%',tex(S,[(r['n'],r['lam']) for r in R if not r['quivers']])).replace('%%EXCEPT%%',EXC(S)).replace('%%NFIT%%','15').replace('%%TOTALS%%',TOT(S)).replace('%%FOLDS%%',FOLDS(S)).replace('%%STRONG%%',STRONG(S))
    assert '%%' not in t; open(sys.argv[1],'w').write(t); print('written',c)
