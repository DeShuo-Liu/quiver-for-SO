"""Builds the note from note.tex.in, chains.json (rule.py), commuting/count_sp*.txt, ordinary.json and logs/.   usage: python3 build.py output.tex"""
import os,sys,json,re
from collections import Counter
H=os.path.dirname(os.path.abspath(__file__)); PK=os.path.join(H,'..'); sys.path.insert(0,PK)
from rule import *
J={(c['n'],tuple(c['partition'])):c for c in json.load(open(os.path.join(PK,'chains.json')))}
O={tuple(o['partition']):o for o in json.load(open(os.path.join(H,'ordinary.json')))}          # from the note on sp(6): number of quivers with ordinary nodes, and whether the closure is normal
def missing(n):
    t=open(os.path.join(PK,'commuting','count_sp%d.txt'%n)).read(); return {eval(a):int(m) for a,m in re.findall(r'^(\([\d, ]+\)) D = .*? missing (\d+)',t,re.M)}
M={n:missing(n) for n in (3,4,5,6)}
def lam(l,mark=''):
    c=Counter(l); return '$('+','.join(str(p) if c[p]==1 else '%d^{%d}'%(p,c[p]) for p in sorted(c,reverse=True))+')'+mark+'$'
STEP=1.07
def pic(c):
    st={j:'+' if t=='gauged' else '-' for g,t in c['reflections'] for j in g}; N=c['nodes']; o=[r'\draw (0,0)--(%.2f,0);'%(STEP*(len(N)-1))]
    for i,(t,a,f) in enumerate(N):
        x='%.2f'%(STEP*i)
        if f: o.append(r'\bo{%s}{%d}'%(x,f))
        o.append((r'\dn{%s}' if t=='Sp' else r'\nd{%s}')%x); o.append(r'\lb{%s}{\%s(%d)%s}'%(x,t,a,'' if t=='Sp' or (i+1)//2 not in st else '^'+st[(i+1)//2]))
    return r'\q{-0.37}{0.52}{%s}'%''.join(o)
def table():
    o=[]
    for l in orbits(6):
        c=J[6,l]; q=O[l]; mark=('' if c['special'] else r'\,\ast')+('' if q['normal'] else r'\,\dagger'); m=M[6][l]
        o.append('%s & %d & %s & %d & %s\\\\[1.2pt]'%(lam(l,mark),c['D'],pic(c),m,q['quivers'] or '--'))
    return r'''\begin{longtable}{@{}p{1.95cm}@{\ }r@{\quad}p{11.6cm}@{\ }>{\centering\arraybackslash}p{1.25cm}@{\ }>{\centering\arraybackslash}p{1.35cm}@{}}
\toprule
$\lambda$ & $D$ & chain & missing & ordinary quivers\\\midrule\endfirsthead
\toprule $\lambda$ & $D$ & chain & missing & ordinary quivers\\\midrule\endhead
\bottomrule\endfoot\bottomrule\endlastfoot
%s
\end{longtable}'''%'\n'.join(o)
def order(f):
    n,m,k=re.findall(r'(\d+) of (\d+) orbits agree through t\^(\d+)',open(os.path.join(PK,'logs',f)).read())[-1]; assert n==m; return int(n),int(k)
if __name__=='__main__':
    t=open(os.path.join(H,'note.tex.in')).read()
    # facts used in the text
    zero=[l for l in orbits(6) if M[6][l]==0]; seven=[l for l in orbits(6) if O[l]['quivers']]; assert len(zero)==9 and len(seven)==7 and set(zero)-set(seven)=={(4,)+(1,)*8,(4,2)+(1,)*6} and set(seven)<set(zero)
    big=[l for l in orbits(6) if any(a=='Sp' and k>2 for a,k,_ in J[6,l]['nodes'])]; assert [l for l in orbits(6) if not O[l]['quivers'] and l not in big]==sorted(set(zero)-set(seven),key=lambda l:(half_dim(l),l)); assert sorted(set(big)&set(seven))==[(2,2,2,2,2,1,1),(2,)*6]
    assert min(M[6][l] for l in big if l not in seven)==2 and max(M[6].values())==10
    ex=lambda n: [l for l in orbits(n) if M[n][l]!=sum(k-2 for a,k,_ in J[n,l]['nodes'] if a=='Sp' and k>2)]
    assert all(M[n][l]<=sum(k-2 for a,k,_ in J[n,l]['nodes'] if a=='Sp' and k>2) for n in M for l in orbits(n)); neq=39-len(ex(6)); print('sum rule for missing functions fails for',{n:ex(n) for n in M})
    sp35=json.load(open(os.path.join(H,'ordinary_sp3_to_sp5.json'))); assert all(M[o['n']][tuple(o['partition'])]==0 for o in sp35 if o['quivers']); 
    Q35={n:{tuple(o['partition']) for o in sp35 if o['n']==n and o['quivers']} for n in (3,4,5)}; Q35[6]=set(seven); Z={n:{l for l in orbits(n) if M[n][l]==0} for n in M}
    assert Z[3]==Q35[3] and Z[4]==Q35[4] and all(Z[n]-Q35[n]=={(4,)+(1,)*(2*n-4),(4,2)+(1,)*(2*n-6)} and Q35[n]<Z[n] for n in (5,6)) and (len(Z[3]),len(Z[4]))==(6,8); print('orbits of sp(3..5) with a quiver:',sum(bool(o['quivers']) for o in sp35),' complete sets:',{n:sum(v==0 for v in M[n].values()) for n in M})
    od=[order(f) for f in ('check_sp2.txt','check_sp3.txt','check_sp4_t32.txt','check_sp5_t24.txt','check_sp6_t18.txt','check_sp7.txt')]; assert [a for a,_ in od]==[3,7,13,23,39,63]
    w={5:'5',6:'6'}
    rep=dict(TABLE=table(),K6=str(od[4][1]),NEQ=str(neq),NNE=str(39-neq),ORDERS=', '.join(r'%d of $\spa_%d$ through $t^{%d}$'%(a,n,k) for n,(a,k) in zip(range(2,8),od)),SEARCH=open(os.path.join(H,'search.tex')).read().strip())
    for k,v in rep.items(): t=t.replace('%%'+k+'%%',v)
    assert '%%' not in t,t[t.index('%%'):][:80]; open(sys.argv[1],'w').write(t); print('written')
