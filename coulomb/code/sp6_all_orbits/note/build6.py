"""Builds sp6_all_orbits_quivers.tex from quivers.json, searches.json and note6.tex.in.  usage: python3 build6.py output.tex"""
import os,sys,json; H=os.path.dirname(os.path.abspath(__file__)); PK=os.path.join(H,'..','..','sp3_to_sp5_all_orbits'); sys.path[:0]=[H,os.path.join(PK,'note'),PK]
import quivers; quivers.FILE=os.path.join(H,'..','quivers.json')
from draw import pic,MACROS
from collections import Counter
R=quivers.load(); S=json.load(open(os.path.join(H,'searches.json')))
def lam_tex(lam,mark=''):
    c=Counter(lam); return '$('+','.join(str(p) if c[p]==1 else '%d^%s'%(p,c[p] if c[p]<10 else '{%d}'%c[p]) for p in sorted(c,reverse=True))+')'+mark+'$'
def fig(q): return pic(q['N'],q['E'],q['sh'],dx=1.0,width=9.4,pos={i:tuple(p) for i,p in enumerate(q['pos'])} if q['pos'] else None)
def copies(q): return '' if q['allowed']==len(q['sh']) else '%d of %d'%(len(q['sh']),q['allowed'])
def mark(r): return ('' if r['special'] else r'\,\ast')+('' if r['normal'] else r'\,\dagger')
def table():
    o=[]
    for r in R:
        if not r['quivers']: continue
        o.append(r'\addlinespace[2pt]')
        for k,q in enumerate(r['quivers']):
            o.append('%s & %s & %s & %s & %s & %s\\\\'%(lam_tex(r['lam'],mark(r)) if k==0 else '',r['D'] if k==0 else '',str(k+1) if len(r['quivers'])>1 else '',fig(q),copies(q),', '.join(r'\ct{%s}'%x for x in q['lit'].split(',')) if q['lit'] else '')+('*' if k<len(r['quivers'])-1 else ''))
    return r'''\begin{longtable}{@{}p{1.75cm}@{\ }r@{\quad}r@{\quad}p{9.75cm}@{\ }p{1.1cm}@{\ }p{1.45cm}@{}}
\toprule
$\lambda$ & $D$ & no. & quiver & copies & literature\\\midrule\endfirsthead
\toprule $\lambda$ & $D$ & no. & quiver & copies & literature\\\midrule\endhead
\bottomrule\endfoot\bottomrule\endlastfoot
%s
\end{longtable}'''%'\n'.join(o)
if __name__=='__main__':
    import text6
    t=open(os.path.join(H,'note6.tex.in')).read(); n=sum(len(r['quivers']) for r in R)
    assert sum(bool(r['quivers']) for r in R)==7 and len(R)==39
    for k,v in dict(MACROS=MACROS,TABLES=table(),NQ=str(n),PARTIAL=text6.PARTIAL,NPART=text6.WORD.get(sum(len(q['sh'])<q['allowed'] for r in R for q in r['quivers']),'%d'%sum(len(q['sh'])<q['allowed'] for r in R for q in r['quivers'])).capitalize(),**text6.texts(R,S,lam_tex)).items(): t=t.replace('%%'+k+'%%',v)
    from quivers import nodes,edges
    ring=pic(nodes('d2 d2 c2 d3 c1 c2 c1 c1 d2 c1 d1 c1 c1'),edges('0-2 2-3 3-4 3-5 5-1 0-6 6=7 7-8 8-9 9-10 8-11 11=12 12-1'),[(0,)*13,(1,)*13],
             pos={4:(0,0),3:(1,0),2:(2,.42),0:(3,.42),6:(4,.42),7:(5,.42),5:(2,-.42),1:(3,-.42),12:(4,-.42),11:(5,-.42),8:(6,0),9:(7,0),10:(8,0)})   # the double cover of (4,2,1^6)
    assert ring.count(r'\tm{4.5}{0.55}')==1; ring=ring.replace(r'\tm{4.5}{0.55}',r'\tm{4.5}{0.29}')   # below the upper edge, away from the labels
    t=t.replace('%%COVERS%%',ring)
    assert '%%' not in t,t[t.index('%%'):][:80]; open(sys.argv[1],'w').write(t); print('written,',n,'quivers')
