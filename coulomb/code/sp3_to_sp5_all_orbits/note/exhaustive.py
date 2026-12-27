"""Table of the 23 orbits without a quiver: data of the dual partitions, number of gauge theories tested, limits of the search with double edges, number of foldings.
Reads searches.json: 'runs' {name: [finished, number]}, 'fold' {lam: {kind of the larger quivers: [cases, finished, finished with one loop, foldings tested]}}, 'double' {lam: [trees, one loop]}  (written by collect.py from the logs)"""
import json,os,sys
from collections import Counter
H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H,os.path.dirname(H)]
from dual_partitions import table,dimC,metaplectic,runname
def lam_tex(lam):
    c=Counter(lam); return '('+','.join(str(p) if c[p]==1 else '%d^%s'%(p,c[p] if c[p]<10 else '{%d}'%c[p]) for p in sorted(c,reverse=True))+')'
def fl(f):
    t,a,big=f; o=[r'\so_{%s}'%b for b in big]+([r'\su_2'+('^%d'%a if a>1 else '')] if a else [])+([r'\mathfrak u_1'+('^%d'%t if t>1 else '')] if t else []); return r'\oplus '.join(o) or '-'
def key(D,h,f): return runname((D,h,f[0],f[1],int(f[2][0]) if f[2] else 0))
def num(n,exact=True):
    if n>=1e9: return ('%.0f billion' if n>=1e10 else '%.1f billion')%(n/1e9)
    if n>=1e6: return '%s million'%('{:,}'.format(int(float('%.2g'%(n/1e6)))).replace(',',r'\,') if n>=1e7 else '%.1f'%(n/1e6))
    n=n if n<100 or exact else int(float('%.2g'%n)); return '%d'%n if n<10000 else '{:,}'.format(n).replace(',',r'\,')
def rows(S,open_):
    o=[]
    for n,lam in open_:
        t=table(n).get(lam,[]); D=dimC(lam)//2; ab=any(lam.count(i)%2==0 and False for i in lam); special=bool(t)
        cl=co=None
        if special:
            x=sorted(t,key=lambda r:r[2]); two=S['Z2'].get(str(lam),False)
            if len(x)==2: co,cl=x
            elif two: co=x[0]
            else: cl=x[0]
        def cell(r):
            if r is None: return ['--','--']
            ok,k=S['runs'].get(key(D,r[2],r[3]),[False,0]); return ['$%d$;\\ $%s$'%(r[2],fl(r[3])),(num(k,False) if ok else 'not finished')]
        tr,lo=S['double'][str(lam)]; f=S['fold'].get(str(lam),{}); nf=sum(x[3] for x in f.values()); open_=any(x[1]<x[0] for x in f.values()); m=metaplectic(n).get(lam)
        me=['--','--']
        if m: q=[S['runs'][x] for x in sorted({runname((D,h,t,a,{'':0,'b':5,'s3':103,'s4':104,'s5':105}[b])) for _,h,(t,a,b) in m})]; me=['$'+','.join(map(str,sorted({x[1] for x in m})))+'$',num(sum(x[1] for x in q),False) if all(x[0] for x in q) else 'not finished']
        o.append(' & '.join(['$'+lam_tex(lam)+('' if special else r'\,\ast')+'$',str(D)]+cell(cl)+cell(co)+me+[tr,lo,(num(nf,False) if nf else '--')+(r'$\,^{\circ}$' if open_ else '')])+r'\\')
    return o
def tex(S,op):
    return r"""\begin{center}\footnotesize\renewcommand{\arraystretch}{1.08}\setlength{\tabcolsep}{3.6pt}
\begin{tabular}{@{}lr|lr|lr|lr|cc|r@{}}\toprule
 & & \multicolumn{4}{c|}{$\rho$ of $\so_{2n+1}$} & \multicolumn{2}{c|}{$\rho$ of $\spa_n$} & \multicolumn{2}{c|}{double edges} & foldings\\
 & & \multicolumn{2}{c|}{closure} & \multicolumn{2}{c|}{double cover} & & & trees & one & \\
$\lambda$ & $D$ & $h$; flavour & tested & $h$; flavour & tested & $h$ & tested & & loop & tested\\\midrule
"""+'\n'.join(rows(S,op))+r"""\bottomrule
\end{tabular}\end{center}"""
