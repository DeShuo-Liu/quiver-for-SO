"""reads the output of t4 or of copies and keeps the quivers whose coefficients of t^2 and t^4 are those of a closure or cover of sp(n) with the same dimension
usage: t4 2 < file | python3 compare.py n [OUT]     or     copies 2 C2 < file | python3 compare.py n [OUT]     OUT: the same quivers as input for ../test_candidates.py"""
import os,sys,re; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
import common
from hits import NS,COV
from hit12 import target,run
def parse(s):
    """'l2[1](l1 2*s1(..))' -> nodes 'u2[1] u1 ..' and edges in the notation of the lists"""
    N=[]; E=[]
    def node(i,par):
        m=re.match(r'(?:(\d+)\*)?([ls])(a?)(\d+)(\[\d+\])?',s[i:]); assert not m[3]; me=len(N); N.append((m[2],'u'+m[4]+(m[5] or ''))); i+=m.end()
        if par is not None: a=N[par][0]; E.append('%d%s%d'%(par,('=' if m[1] else '-') if a==m[2] else {'l':'>R','s':'<L'}[a][bool(m[1])],me))
        if s[i:i+1]=='(':
            i+=1
            while s[i]!=')': i=i+1 if s[i]==' ' else node(i,me)
            i+=1
        m=re.match(r'\{\d+\}',s[i:]); return i+(m.end() if m else 0)
    node(0,None); return N,E
if __name__=='__main__':
    n=int(sys.argv[1]); A={}; C={}; dim=lambda w: NS[w][0] if w in NS else COV[w]['D']; tot=k=0; out={}
    for w in set(NS)|set(COV):
        if w.startswith('sp%d_'%n): D=dim(w.split('~')[0]); T=target(w,4); (C if '~' in w else A).setdefault((D,T[4] if len(T)>4 else None),[]).append(w)
    assert len(set(sum(A.values(),[])))=={3:7,4:13,5:23,6:39}[n]
    for l in sys.stdin:
        tot+=1; D=int(re.match(r'D=(\d+)',l)[1])
        if '| copies' in l:
            a,b=l.split(' | copies '); N,E=parse(a.split(' ',1)[1].split(' ; ')[0]); R=run(['x | %s | %s'%(' '.join(x for _,x in N),' '.join(E))],4)[0]        # both programs number the long parts in the order of their first nodes
            t4=0
            for x in b.split(): h,c=x.split(':'); r=R[sum(1<<i for i,y in enumerate(h) if y=='1')]; assert r[2]==int(c),l; t4+=r[4]
        else:
            m=re.search(r': t\^2 (\d+) t\^4 (\d+) odd',l); assert m and 'ERROR' not in l,l; t4=int(m[2])
        if (D,t4) in A or (D,t4) in C:
            k+=1; N,E=parse(re.sub(r'^D=\d+ (no box, t\^2 \d+ )?','',l).split(' : ')[0].split(' ; ')[0]); out.setdefault('%s | %s'%(' '.join(x for _,x in N),' '.join(E)),set()).update(A.get((D,t4),[])+C.get((D,t4),[])); print(l.strip(),'| t^4',t4,'|',' '.join(A.get((D,t4),[])),'/',' '.join(C.get((D,t4),[])))
    if len(sys.argv)>2: open(sys.argv[2],'w').writelines('%s | %s\n'%(','.join(sorted(v)),q) for q,v in out.items())
    print(tot,'lines,',k,'with t^2 and t^4 of a closure (before /) or a cover (after /) of the same dimension')
