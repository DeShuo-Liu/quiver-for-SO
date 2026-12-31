"""Builds coulomb/so12_so13_all_orbits_quivers.tex from quivers.json (the list of quivers) and note.tex.in (the text).  The drawings are those of
../../so5_to_so11_all_orbits/note/draw.py."""
import os,sys,re; H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.dirname(H))
import paths12
from collections import Counter
from draw import pic,MACROS,R as num
from quivers12 import load
from orbits12 import orbits
import rule12,check_list12
R=load(); T={(r['n'],r['lam']):r for r in R}
LOOPS={}                                                                     # positions of the nodes of a quiver with a closed loop: (n, partition) -> {node: (x,y)}
def lam_tex(lam,mark=''):
    c=Counter(lam); return '$('+','.join(str(p) if c[p]==1 else '%d^%s'%(p,c[p] if c[p]<10 else '{%d}'%c[p]) for p in sorted(c,reverse=True))+')'+mark+'$'
def ref(l): return l if not l or l=='rule' else ', '.join(r'\ct{%s}'%x for x in l.split(','))
def fig(r,q,dx,width):
    N,E,O=q['N'],q['E'],q['ortho']; br=None
    if q['kind']=='refl': br=((O[0],O[-1]),r'\mathrm S('+r'\times'.join(r'\Ort(%d)'%(2*N[i][1]) for i in O)+')'); assert E==[(i,i+1,'-') for i in range(len(N)-1)]
    s=pic(N,E,q['sh'],bool(q['box']),O,dx=dx,width=width,pos=LOOPS.get((r['n'],r['lam'])) if q['kind']=='loop' else None,bracket=br)
    if len(O)>2:                                                             # a tick of the bracket at every reflected node
        d=min(dx,width/(len(N)-1)); m=re.search(r'\\draw\[thin\] \([^,]*,([^)]*)\)--',s); y=float(m[1]); assert '(%s,%s)'%(num(d*O[0]),num(y)) in s
        s=s.replace(m[0],''.join(r'\draw[thin] (%s,%s)--(%s,%s);'%(num(d*i),num(y),num(d*i),num(y-0.1)) for i in O[1:-1])+m[0],1)
    if q['even'] is not None:
        w=r'{\U(%d)}'%N[q['even']][1]; a,b=s.rsplit(w,1); assert q['even']==len(N)-1 and N[-1][0]=='u'; s=a+w[:-1]+r'_{\rm ev}}'+b      # labels are in the order of the nodes
    for i in range(len(N)):                                                  # label of a node with four legs a little lower, away from the lines
        if sum(i in e[:2] for e in E)==4:
            l=r'\lb{%s}{%s}{'; g=r'\SO(%d)'%(2*N[i][1]) if N[i][0]=='d' else r'\Sp(%d)'%N[i][1] if N[i][0]=='c' else r'\U(%d)'%N[i][1]
            m=[x for x in re.finditer(r'\\lb\{([^}]*)\}\{0\}\{(\\(?:SO|Sp|U)\(\d+\))',s) if x[2]==g]; assert len(m)==1,(s,g); s=s[:m[0].start()]+l%(m[0][1],'-0.075')+m[0][2]+s[m[0].end():]
    x=sorted(float(a) for a in re.findall(r'\\lb\{([^}]*)\}\{0\}',s)); P="'" in s                # long chains in the appendix: smaller labels
    if P and min((b-a for a,b in zip(x,x[1:])),default=9)<0.80: s=s.replace(r'\lb{',r'\ls{')
    return s
def copies(q):
    if q['kind']=='even': return 'even sum'
    return '' if q['allowed'] in (None,len(q['sh'])) else '%d of %d'%(len(q['sh']),q['allowed'])
FAM=lambda n,lam:lam in ((3,)+(1,)*(n-3),(2,2)+(1,)*(n-4))
SPLIT={}                                                                     # (n, partition): names, number in the table, quivers in the appendix
def rows(n):
    o=[]
    for r in R:
        if r['n']!=n: continue
        lam=r['lam']; L=r['quivers']; names=[lam_tex(lam,('' if r['special'] else r'\,\ast')+('' if r['normal'] else r'\,\dagger'))]; main,rest=L,[]
        if n==12 and all(a%2==0 for a in lam): names=['%s$^{\\rm I}$, %s$^{\\rm II}$'%((lam_tex(lam),)*2)]
        if FAM(n,lam): k=max([i for i,q in enumerate(L) if q['lit']]+[0])+1; main,rest=L[:k],L[k:]; SPLIT[n,lam]=(names,k,rest)
        o.append(r'\addlinespace[2pt]')
        for k,q in enumerate(main): o.append('%s & %s & %s & %s & %s & %s\\\\'%(names[0] if k==0 else '',r['D'] if k==0 else '',k+1 if len(L)>1 else '',fig(r,q,1.0,9.7),copies(q),ref(q['lit'])))
        if rest: o.append(r' & & & \multicolumn{3}{l}{nos.\ %d to %d are in the appendix}\\'%(len(main)+1,len(L)))
    return '\n'.join(o)
def count(n): return sum(len(r['quivers']) for r in R if r['n']==n)
ORB={12:'27 partitions, 30 orbits',13:'34 orbits'}
def table(n):
    return r'''\begin{longtable}{@{}p{2.2cm}@{\ }r@{\quad}r@{\quad}p{10.5cm}@{\ }p{1.35cm}@{\ }p{1.1cm}@{}}
\multicolumn{6}{@{}l}{\normalsize\hd{$\so_{%d}$: %s, %d quivers}}\\*[2pt]\toprule
$\lambda$ & $D$ & no. & quiver & copies & lit.\\\midrule\endfirsthead
\toprule $\lambda$ & $D$ & no. & quiver & copies & lit.\\\midrule\endhead
\bottomrule\endfoot\bottomrule\endlastfoot
%s
\end{longtable}'''%(n,ORB[n],count(n),rows(n))
def appendix():
    o=[]
    for (n,lam),(names,k,rest) in SPLIT.items():
        o.append(r'\needspace{1.9cm}\hd{$\so_{%d}$, %s} \ ($D=%d$)\nopagebreak\par'%(n,names[0],T[n,lam]['D']))
        for i,q in enumerate(rest): assert not q['lit'] and not copies(q); o.append(r'\qi{%d}{%s}'%(k+i+1,fig(T[n,lam],q,0.95,7.0)))
    return '\n'.join(o)
if __name__=='__main__':
    assert [(r['n'],r['lam']) for r in R]==[(n,l) for n in (12,13) for l in orbits(n)]
    t=open(os.path.join(H,'note.tex.in')).read().replace('%%MACROS%%',MACROS.rstrip()+'\n'+r'\newcommand{\ls}[3]{\node[font=\fontsize{6}{7}\selectfont,inner sep=0pt] at (#1,{#2-0.265}) {$#3$};}')
    f=lambda n,l:len(T[n,l]['quivers']); a=[f(n,(3,)+(1,)*(n-3)) for n in (12,13)]; b=[f(n,(2,2)+(1,)*(n-4)) for n in (12,13)]; c=[count(n) for n in (12,13)]
    for k,v in (('%%C1%%',c),('%%C2%%',a),('%%C3%%',b),('%%C4%%',[x-y-z for x,y,z in zip(c,a,b)])): t=t.replace(k,' & '.join(map(str,v)))
    t=t.replace('%%TOTAL%%',str(sum(c))).replace('%%TABLES%%',table(12)+'\n'+table(13)).replace('%%APPENDIX%%',appendix())
    X=list(rule12.compare()); assert all(x[3] and x[4]==0 for x in X); t=t.replace('%%LIST%%',' & '.join(str(len(T[x[0],x[1]]['quivers'])) for x in X))
    w=['%s %s for %s of $\\so_{%d}$'%('nos.' if len(x[5])>1 else 'no.',' and '.join(map(str,x[5])),lam_tex(x[1]),x[0]) for x in X if x[5]]
    t=t.replace('%%EXTRA%%','The quivers that the rule does not give are '+', '.join(w[:-1])+' and '+w[-1]+'.')
    X=check_list12.run(); assert not (X['wrong'] or X['bad'] or X['one'] or X['twice'] or X['missing']) and X['total']==sum(c)
    assert not X['extra']                                                    # every tree quiver of the list was also found by the search, as the text says
    S=open(os.path.join(H,'search.tex.in')).read().rstrip('\n'); t=t.replace('%%SEARCH%%',S)
    assert '%%' not in t.replace('%%%',''); open(os.path.join(H,'..','..','..','so12_so13_all_orbits_quivers.tex'),'w').write(t); print('written',c,sum(c))
