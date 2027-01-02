"""Sorts all quivers with a double or triple edge in the four lists of the earlier notes: folded quiver, mixed quiver, triality of so(8), or something else."""
import sys,json,os,collections
from normal_form import nodes,edges,copies,form,key
from quiver import folded
import mixed
CODE=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')
if len(sys.argv)>1: CODE=sys.argv[1]
def K(q):
    ev=q.get('even'); return key(form(nodes(q['nodes']),edges(q['edges']),copies(q['copies']),([ev] if isinstance(ev,int) else ev) if ev is not None else None))
def mixedkeys(alg,n,lam):
    if alg=='so' and n>=6 and lam[:2]==(2,2) and set(lam[2:])<={1}: W=mixed.minimal_so(n)
    elif alg=='so' and n>=6 and lam[0]==3 and set(lam[1:])=={1}: W=mixed.next_so(n)
    elif alg=='sp' and lam==(2,)+(1,)*(2*n-2): W=mixed.minimal_sp(n)
    else: return set()
    return {key(form(*w)) for w in W}
DBL=('>','<','>>','<<','R','L'); T=collections.Counter(); rest=[]; have=collections.defaultdict(list); no=collections.defaultdict(list); K8={}; per=[]
data=[(alg,r) for f,alg in (('so5_to_so11_all_orbits','so'),('so12_so13_all_orbits','so'),('sp3_to_sp5_all_orbits','sp'),('sp6_all_orbits','sp')) for r in json.load(open(os.path.join(CODE,f,'quivers.json')))]
for alg,r in data:
    if alg=='so' and tuple(r['partition'])==(3,1,1,1,1,1): K8={K(q):i+1 for i,q in enumerate(r['quivers'])}
for alg,r in data:
    lam=tuple(r['partition']); n=r['n']; Q=r['quivers']; D=[(i+1,q) for i,q in enumerate(Q) if any(e[2] in DBL for e in edges(q['edges']))]
    (have if D else no)[alg,n].append(lam)
    if not D: continue
    f=folded(alg,lam); kb=key(form(f[0],f[1],None,f[2])) if f and not f[3] else None; km=mixedkeys(alg,n,lam); c=collections.Counter()
    for i,q in D:
        k=None if q.get('kind')=='third' else K(q)
        t='folded' if k==kb and k else 'mixed' if k in km else 'triality' if (alg,n,lam)==('so',7,(3,2,2)) and k in K8 else 'other'
        c[t]+=1; T[alg,t]+=1
        if t=='other': rest.append('%s(%d) (%s) no. %d:  %s | %s | %s'%(alg,n,','.join(map(str,lam)),i,q['nodes'],q['edges'],q['copies']))
    per.append((alg,n,lam,dict(c)))
for k in sorted(T): print(k,T[k])
print('all:',sum(T.values())); print('other:'); print('\n'.join(rest))
print('orbits with such a quiver:')
for k in sorted(have): print(k,' '.join('('+','.join(map(str,l))+')' for l in have[k]))
print('orbits (2^2k,1^m), (3,2^2k,1^m) of so(N) and (2^k,1^m) of sp(n) without one:')
for k in sorted(no): print(k,' '.join('('+','.join(map(str,l))+')' for l in no[k] if l and (l[0]<=2 or k[0]=='so' and l[0]==3 and max(l[1:]+(0,))<=2)))
