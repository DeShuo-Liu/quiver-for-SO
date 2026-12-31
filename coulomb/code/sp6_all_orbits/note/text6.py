"""texts of the note that depend on the searches (searches.json, written by collect6.py)"""
from collections import Counter
PARTIAL=r'''$(2^k,1^{12-2k})$ with $k<6$, no.~1 & half-odd fluxes on the long $\U(k)$ & double cover\\
$(2,1^{10})$ no.~2 & half-odd fluxes on all nodes & $\C^{12}$\\
$(2,1^{10})$ no.~3 and no.~4 & half-odd on all nodes before the $\Rightarrow$ & $\C^{12}$\\
$(2,1^{10})$ no.~5 to no.~8 & half-odd on the long part at the right end & $\C^{12}$\\
$(2^2,1^8)$ no.~2 & half-odd on only one of the two long end nodes & minimal orbit of $\sla_{12}$\\\bottomrule'''
WORD={0:'none',1:'one',2:'two',3:'three',4:'four',5:'five',6:'six',7:'seven',8:'eight',9:'nine',10:'ten',11:'eleven',12:'twelve'}
def und(L): return L[0] if len(L)==1 else ', '.join(L[:-1])+' and '+L[-1]
def big(n):
    if n>=1e9: return '%.1f billion'%(n/1e9) if n<1e10 else '%d billion'%round(n/1e9)
    if n>=1e6: return '%.1f million'%(n/1e6) if n<1e7 else '%d million'%round(n/1e6)
    return '%d'%n if n<10000 else '{:,}'.format(int(float('%.2g'%n))).replace(',',r'\,')
def flav(f):
    t,a,b=f; o=[r'\so_{%d}'%x if x<100 else r'\spa_%d'%(x-100) for x in b]+([r'\su_2'+('^%d'%a if a>1 else '')] if a else [])+([r'\mathfrak u_1'+('^%d'%t if t>1 else '')] if t else []); return r'\oplus '.join(o) or '-'
def texts(R,S,lam_tex):
    op=[r for r in R if not r['quivers']]; s=lambda r:S[str(r['lam'])]; full=lambda r: all(d[4] for d in s(r)['data'])
    RUN={d[0]:d for r in R for d in s(r)['data']}; ORB={}
    for r in op:
        for d in s(r)['data']: ORB.setdefault(d[0],[]).append(r)
    fin=[r for r in op if s(r)['data'] and full(r)]; no=[r for r in op if s(r)['data'] and not full(r)]
    tot=sum(RUN[k][5] for k in ORB if RUN[k][4]); nrun=len([k for k in ORB if RUN[k][4]])
    fo=[r for r in op if s(r)['folds'][1]==s(r)['folds'][0]]; mark=lambda r: '' if r['special'] else r'\,\ast'
    # the numbers of the finished parts
    T=[]
    for r in sorted(op,key=lambda r:(r['D'],r['lam'])):
        x=s(r); so=[d for d in x['data'] if d[1]=='so']; sp=[d for d in x['data'] if d[1]=='sp']
        def cell(L):
            if not L: return '--'
            return ', '.join('%d'%d[2] if d[4] else r'\emph{%d}'%d[2] for d in L)
        done=[d for d in x['data'] if d[4]]; n=sum(d[5] for d in done); c=x['folds']
        b=[(e,m,'') for e,m,_ in x['double'].get('tree',[])]; b+=[(e,m,'^-') for e,m,_ in x['double'].get('treeL',[]) if not any(y[0]>=e and y[1]>=m for y in b)]; b=', '.join('$%d/%d%s$'%y for y in sorted(b,key=lambda y:-y[1]))
        T.append(' & '.join([lam_tex(r['lam'],mark(r)),str(r['D']),cell(so),cell(sp),big(n) if done else '--',b or '--',('%d of %d'%(c[1],c[0]) if c[1]<c[0] else 'all %d'%c[0]) if c[1] else '--',big(c[2]) if c[1] else '--'])+r'\\')
    half=(len(T)+1)//2
    tab=r'''\begin{center}\footnotesize\renewcommand{\arraystretch}{1.06}\setlength{\tabcolsep}{5pt}
\begin{tabular}{@{}lr|cc|r|c|rr@{}}\toprule
 & & \multicolumn{3}{c|}{no double edges} & double & \multicolumn{2}{c}{foldings}\\
$\lambda$ & $D$ & $h$, $\rho$ of $\so_{13}$ & $h$, $\rho$ of $\spa_6$ & tested & edges, $a/b$ & cases & tested\\\midrule
'''+'\n'.join(T)+r'''\bottomrule
\end{tabular}\end{center}'''
    Dm=max([r['D'] for r in fin],default=0)
    strong='This is the result of a search and not a proof.'
    def upto(kind):                                                             # largest D up to which every orbit has the search for balanced trees with six double (triple) edges
        bad=[r['D'] for r in R if not any(e==0 and m>=6 for e,m,_ in s(r)['double'].get(kind,[]))]; return min(bad)-1 if bad else 99
    b2,b3=upto('treeB'),upto('tree3B'); where=lambda b: 'every orbit' if b==99 else 'every orbit with $D\\le%d$'%b
    balhow='for %s all trees in which every node is balanced, with at most six double edges, and more for the smaller orbits (section~5)'%where(b2)
    balsearch='For %s it covers all trees in which every node is balanced, with at most six double edges%s. '%(where(b2),('' if b3<15 else ', and the same with triple edges' if b3==b2 else ', and for %s the same with triple edges'%where(b3)))
    how=r'For 31 of the 32 orbits, all except $(3^2,2,1^4)$, S-duality predicts the dimension and the flavour symmetry of the Higgs branch that a gauge theory with such a Coulomb branch must have. For %d of them I tested all gauge theories with these data and with the nodes of section~5 that are trees or have one closed loop, without a bound on the over-balance. None fits. For the other %d, all with $D\ge%d$, this search is not finished. For trees of $\U(r)$ nodes alone, with ordinary, double or triple edges, the search is complete, and only the six quivers no.~1 of $(2^k,1^{12-2k})$ fit. Other quivers with double edges I tested only in part: BALHOW.'%(len(fin),len(no),min(r['D'] for r in no))
    how=how.replace('BALHOW',balhow)
    search=r'''\hd{Why the chain with ordinary nodes fails.} If $\rho$ is a partition of $\so_{13}$ that is dual to $\lambda$, the theory $T_\rho[\SO(13)]$ \ct{3}, \ct{4} should have the closure of $\lambda$ as its Coulomb branch. It is a chain in which every $\Sp(k)$ node sees $4k$ half-hypermultiplets instead of the $4k+2$ that it needs, so the sum over its fluxes diverges. By my own derivation from \ct{5}, which is not a proof, such a node can be replaced by a gauge theory for $k=1$ and $k=2$. For $k=3$ one would need the $E_7$ theory of Minahan and Nemeschansky, which is not a gauge theory. (The later note \file{sp6\_all\_orbits\_chains.pdf} uses a finite function for every $k$ instead.) Of the 32 orbits, 21 are special, and all of these except $(4,2,1^6)$ have a node with $k\ge3$ for every such $\rho$. The other 11 have no dual $\rho$ of $\so_{13}$.

\hd{A formula with cubic vertices} exists for $(4,2,1^6)$ and $(4,1^8)$, as for $(4,2,1^4)$ and $(4,1^6)$ of $\spa_5$. It has half-hypermultiplets in the $(2,2,2)$ of three $\Sp(1)$ nodes and agrees with both orbits through $t^{12}$ (\file{cubic\_vertex.py}). Such a vertex is not an edge, so I do not count it as a quiver.

\hd{Search without double edges.} The orbit $\lambda$ is dual to a partition $\rho$ of $\so_{13}$, or of $\spa_6$ if the theta angle is $\pi$ \ct{6}, \ct{7}. The Higgs branch has quaternionic dimension $h=36-\hf\dim_\C O_\rho$, and its flavour algebra is the centraliser of $\rho$. This gives 67 different pairs for the closures and their covers. For each pair I test every quiver with these data that is a tree or has one closed loop. The nodes are $\SO$ and $\Sp$ of rank at most 8 and $\U(r)$ with $r\le6$, also with one or two hypermultiplets in the adjoint or antisymmetric representation. The edges can have any multiplicity, but between two $\SO$ or two $\Sp$ nodes only an even one is a hypermultiplet. At most six nodes are $\U(r)$ or $\SO(2)$, because each of them gives the Coulomb branch a $\U(1)$ symmetry, and $\spa_6$ has rank six. The finished pairs of the 32 orbits contain about NTOTAL quivers. For $h\le6$ I also tested quivers with two closed loops.

\hd{Trees of $\U(r)$ nodes.} Here the search needs no bound. Every $\U(r)$ node gives the Coulomb branch a $\U(1)$ symmetry, so there are six nodes with a box or seven without one, and $D\le36$ limits the ranks. I tested all these trees with ordinary and double edges, or with ordinary and triple edges, none of them counted twice. For double edges I also allowed half-odd fluxes on the long parts, with a box at most 4 above its least value (\file{search/unitary}). Only the six quivers no.~1 agree with a closure, in several forms. The same holds for $\spa_3$, $\spa_4$ and $\spa_5$. With ordinary edges, a closed loop of $\U(r)$ nodes would give the Higgs branch a $\U(1)$ symmetry. By S-duality this means $H^2(O_\lambda)\ne0$, but this group vanishes for every nilpotent orbit of $\spa_n$.

\hd{Other quivers with double and triple edges.} The first search has bounds: $a/b$ in the table means trees with a total over-balance of at most $a$ and at most $b$ double edges, and a minus sign means that no node has a hypermultiplet of its own. It also allows single ordinary edges between two $\SO$ or two $\Sp$ nodes. BALSEARCHA smaller one covers a closed loop of $\SO$ and $\Sp$ nodes together with double edges (\file{search\_limits.txt}). The second search has no such bounds. If the double edges separate a long part of the quiver from a short part, the quiver is the folding of a larger one that has the short part twice \ct{8}, \ct{9}. As for $\spa_5$, I take the data of the larger quiver from the orbits of $\sla_{12}$, $\spa_6$ and $\spa_{6+m}$ whose fixed locus is the closure of $\lambda$, and test all foldings that are trees. The table gives the finished cases and the number of foldings tested.

\hd{Double covers.} The double cover of $(4,2,1^6)$ is the Coulomb branch of a closed ring that sums both copies of the lattice. This continues the ring for $(4,2,1^4)$ of $\spa_5$:
\begin{center}%%COVERS%%\end{center}
I see no $\Z_2$ of this ring that would give the orbit itself: exchanges of equal parts, reflections of the $\SO$ nodes and topological signs do not. For $(2^2,1^8)$ such quotients exist: the row of 11 nodes $\U(1)$ with a box $1$ at each end, divided by its reflection \ct{8}, and quotients of three of the five quivers that I found for its double cover (\file{cover\_quotients.py}).

\begin{table}[!t]\setlength{\parskip}{4pt}\noindent\hd{The searches for each orbit.} A value of $h$ in \emph{italics} means that the search with this $\rho$ is not finished, and the numbers are for the finished ones. A dash means that there is no such $\rho$ or that the search was not finished.
NTABLE\end{table}'''.replace('NTOTAL',big(tot)).replace('NTABLE',tab)
    search=search.replace('BALSEARCH',balsearch)
    G={}                                                                        # the bounds of the direct search for the orbits with a quiver
    for r in R:
        if r['quivers']: e,m,_=max(s(r)['double']['tree']); G.setdefault((e,m),[]).append(lam_tex(r['lam']))
    bounds=und(['$%d/%d$ for %s'%(e,m,und(L)) for (e,m),L in sorted(G.items(),reverse=True)])
    limits=r'''\item \hd{The seven orbits with a quiver.} The same searches find exactly the quivers of section~3 for them. The bounds $a/b$ for double edges are BOUNDS.
\item \hd{Not covered.} Three or more closed loops, and two for $h>6$; nodes $\SU(r)$ with $r\ge3$, except one such node in quivers without double edges: with $r\le8$ for the data with $h\le HSU$ that have a $\mathfrak u_1$ factor, and with any $r$ in trees of $\U$ nodes without boxes; closed loops together with double edges, beyond the small bounds in \file{search\_limits.txt}; larger quivers with double edges that are not foldings; the italic entries of the table; quotients by finite groups, except the $\Z_2$ quotients in section~5. The file \file{search\_limits.txt} lists what is finished for each orbit.
\item \hd{Literature.} I found only the unitary quivers no.~1 of $(2^k,1^{12-2k})$ in the literature \ct{1}. That a quiver has no entry does not show that it is new.'''.replace('BOUNDS',bounds).replace('HSU',str(max(int(x.split('_')[1]) for x in S['su'])))
    refs=r'''\rf{1}{A. Hanany, R. Kalveks, \emph{Quiver theories for moduli spaces of classical group nilpotent orbits}}{1601.04020}
\rf{2}{S. Cremonesi, G. Ferlito, A. Hanany, N. Mekareeya, \emph{Coulomb branch and the moduli space of instantons}}{1408.6835}
\rf{3}{D. Gaiotto, E. Witten, \emph{S-duality of boundary conditions in $\mathcal N=4$ super Yang--Mills theory}}{0807.3720}
\rf{4}{S. Cremonesi, A. Hanany, N. Mekareeya, A. Zaffaroni, \emph{$T^\sigma_\rho(G)$ theories and their Hilbert series}}{1410.1548}
\rf{5}{B. Assel, S. Cremonesi, \emph{The infrared fixed points of 3d $\mathcal N=4$ $USp(2N)$ SQCD theories}}{1802.04285}
\rf{6}{O. Chacaltana, J. Distler, Y. Tachikawa, \emph{Nilpotent orbits and codimension-two defects of 6d $\mathcal N=(2,0)$ theories}}{1203.2930}
\rf{7}{D. Barbasch, J.-J. Ma, B. Sun, C.-B. Zhu, \emph{On the notion of metaplectic Barbasch--Vogan duality}}{2010.16089}
\rf{8}{A. Bourget, A. Hanany, D. Miketa, \emph{Quiver origami: discrete gauging and folding}}{2005.05273}
\rf{9}{A. Bourget, J. Grimminger, A. Hanany, R. Kalveks, M. Sperling, Z. Zhong, \emph{Folding orthosymplectic quivers}}{2107.00754}
\item[\hypertarget{r10}{[10]}] H. Kraft, C. Procesi, \emph{On the geometry of conjugacy classes in classical groups}, \href{https://doi.org/10.1007/bf02565876}{Comment. Math. Helv. 57 (1982) 539}.'''
    return dict(STRONG=strong,HOW=how,SEARCH=search,LIMITS=limits,REFS=refs)
