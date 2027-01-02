"""The smallest orbits (2^2,1^(N-4)) and (3,1^(N-3)) of so(N): move 1 on a set of chain nodes, no two of them adjacent."""
import sys; sys.dont_write_bytecode=True
from fractions import Fraction as Fr
from flevel import F,add,sc,spin
from normal_form import key,form,nodes,edges,copies
from load import load,theory
H=Fr(1,2)
def marked(N,kind,I):
    """chain SO(2)_w - S_1 - ... - S_n - end;  kind 'min': n=N-5, end = SO(2);  'nmin': n=N-4, end = O(2) = Sp(1)[4].  I: set of marked positions 1..n (and n+1 for the end of 'nmin')"""
    n=N-5 if kind=='min' else N-4; V=['w0']+['z%d'%i for i in range(1,n+1)]+['w%d'%(n+1)]; T=[]; G=[]; fl={}
    sp=lambda i: 1<=i<=n or (kind=='nmin' and i==n+1)
    f=lambda i: {V[i]:1} if 0<=i<=n+1 else {}
    for i in range(n+2):
        if i in I: continue
        if sp(i): T+=[({V[i]:2},-2,1),({V[i]:1},2 if i<=n else 4,0)]
    for i in range(n+1):
        if i in I or i+1 in I: continue
        T+=[(add(f(i),f(i+1),s),1,0) for s in (1,-1)]
    keep=[V[i] for i in range(n+2) if i not in I]; names=list(keep); S={}
    for i in I:
        L=spin([f(i-1),f(i+1),{}]); S['e%d'%i]=L[0]; names.append('e%d'%i); T+=[(add({'e%d'%i:1},l,-1),1,0) for l in L]
    for v in keep: G.append({v:Fr(1),**{e:Fr(s.get(v,0)) for e,s in S.items() if s.get(v,0)}})
    G+=[{e:Fr(1)} for e in S]
    return F(names,T,G)
def indep(n):
    """all subsets of 1..n without neighbours"""
    out=[()]
    for i in range(1,n+1): out+=[s+(i,) for s in out if not s or s[-1]<i-1]
    return out
def rule2(N,kind):
    n=N//2
    if kind=='min':
        if N==5: return 'u1 u1[1]','0>1'
        if N==6: return 'u1[1] u1 u1[1]','0-1 1-2'
        u=['u1','u2[1]']+['u2']*(n-3 if N%2 else n-4); k=len(u); e=['%d-%d'%(i,i+1) for i in range(k-1)]
        return ' '.join(u+(['u1'] if N%2 else ['u1','u1'])),' '.join(e+(['%d>%d'%(k-1,k)] if N%2 else ['%d-%d'%(k-1,k),'%d-%d'%(k-1,k+1)]))
    u=['u2[2]']+['u2']*(n-2 if N%2 else n-3); k=len(u); e=['%d-%d'%(i,i+1) for i in range(k-1)]
    return ' '.join(u+(['u1'] if N%2 else ['u1','u1'])),' '.join(e+(['%d>%d'%(k-1,k)] if N%2 else ['%d-%d'%(k-1,k),'%d-%d'%(k-1,k+1)]))
def every_second(N,kind):
    """the marks that give rule 2: every second S node, such that the end of the quiver is right"""
    if kind=='min': return tuple(range(1,N-4,2))
    return tuple(range(N-3,0,-2))[::-1]
if __name__=='__main__':
    R={(r['alg'],r['n'],tuple(r['partition'])):r['quivers'] for r in load()}
    for kind in ('min','nmin'):
        for N in range(5,24):
            r2=rule2(N,kind); k2=key(form(nodes(r2[0]),edges(r2[1]))); I=every_second(N,kind); ok=key(marked(N,kind,I).theory())==k2
            s='so(%d) %s: chain with %d nodes, marked nodes %s = rule 2 (%s | %s): %s'%(N,'(2^2,1^%d)'%(N-4) if kind=='min' else '(3,1^%d)'%(N-3),(N-3 if kind=='min' else N-2),I,r2[0],r2[1],ok)
            if N<=13:
                p=(2,2)+(1,)*(N-4) if kind=='min' else (3,)+(1,)*(N-3); Q=R['so',N,p]; n=(N-5 if kind=='min' else N-3); K={key(marked(N,kind,J).theory()):J for J in indep(n)}; hit=[i+1 for i,q in enumerate(Q) if key(theory(q)) in K]
                s+='   | of %d listed quivers %d come from the chain by move 1 alone (not: %s)'%(len(Q),len(hit),[i+1 for i in range(len(Q)) if i+1 not in hit][:30])
            print(s)
