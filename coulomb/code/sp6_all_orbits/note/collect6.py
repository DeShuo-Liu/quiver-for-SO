"""searches.json from the results in ../search (runs.txt, su.txt, cases.txt, folding_cases.txt, direct.txt, loops.txt, unitary/unitary.txt): what was tested for every orbit of sp(6).  usage: python3 collect6.py [show]"""
import json,os,re,sys
H=os.path.dirname(os.path.abspath(__file__)); PK=os.path.join(H,'..','..','sp3_to_sp5_all_orbits'); sys.path[:0]=[PK]
from dual_partitions import bothdata,parts,isB,isC,dimB,dimC,T as transpose,fastC,flav
from collections import Counter
F=lambda a:os.path.join(H,'..','search',a)
ORB=sorted([p for p in parts(12) if isC(p) and p[0]>1],key=lambda l:(-dimC(l),[-x for x in l]))
name=lambda D,d:'%d_%d_%d%d_%s'%(D,d[0],d[1],d[2],','.join(map(str,d[3])) or 0)
# 1. data without double edges
T={}
for l in open(F('runs.txt')):                                      # R: at most five nodes U(r) or SO(2), X: exactly six, N: at most six
    m=re.match(r'([RXN])(\S+) finished trees (\d+) with a loop in a branch (\d+) two loops (\d+) on the cycle (\d+) .*candidates (\d+)',l)
    if m: T[m[1],m[2]]=((int(m[3])+int(m[4])+int(m[6]))//2,int(m[7]))      # every quiver is built about twice
RT={}
for _,k in T:
    v=[T['N',k]] if ('N',k) in T else [T['R',k],T['X',k]] if ('R',k) in T and ('X',k) in T else []
    if v: RT[k]=tuple(map(sum,zip(*v)))
B=bothdata(6); SO=set(); DATA={}                                     # SO: data that belong to a partition of so(13)
for r in parts(13):
    if isB(r):
        l=list(r); l[-1]-=1; l=fastC(transpose(fastC(tuple(x for x in l if x)))); t,a,_=flav(r); c=Counter(r)
        SO.add((l,36-dimB(r)//2,t,a,tuple(sorted([100+m//2 for p,m in c.items() if p%2==0 and m>4]+[5 for p,m in c.items() if p%2==0 and m==4]+[m for p,m in c.items() if p%2 and m>4]))))
for lam in ORB:
    D=dimC(lam)//2
    DATA[lam]=[[name(D,d),'so' if (lam,)+tuple(d) in SO else 'sp',d[0],[d[1],d[2],list(d[3])],name(D,d) in RT,RT.get(name(D,d),(0,0))[0],name(D,d)+'2' in RT] for d in sorted(B.get(lam,()))]
# 2. foldings: cases -> orbits
CASE={}
for l in open(F('cases.txt')): a,b=l.split('#'); w=a.split(); CASE[w[0]]=[int(w[1]),int(w[3]),sorted({tuple(map(int,x.split('<')[0].split(','))) for x in b.split()}),int(w[-1])]
DONE={}; LINES={}                                                 # finished cases; one line can stand for several cases with the same data
for l in open(F('folding_cases.txt')):
    m=re.match(r'(\S+) case (\S+) (<=|=)(\d+) trees (\d+) with a loop in a branch (\d+) on the cycle (\d+)',l); loop=m[1].endswith('L')
    v=LINES.setdefault((m[2],loop),{}); v[m[3]+m[4]]=(int(m[5]),int(m[6])+int(m[7]))
LINES={k:v for k,v in LINES.items() if any(y[0]=='<' for y in v)}     # an =6 run of a case that was done with a larger limit adds nothing
for (k,loop),v in LINES.items():                                    # the limit for the nodes U(r) and SO(2) of the larger quiver has to be the rank of its symmetry
    for c in k.split(','):
        top=max(int(x[2:]) for x in v if x[0]=='<')
        if top>=CASE[c][3] or (top==5 and CASE[c][3]==6 and '=6' in v): DONE.setdefault(c,set()).add(loop)
LINES={k:tuple(map(sum,zip(*[x for y,x in v.items() if not (y=='<=5' and '<=6' in v)]))) for k,v in LINES.items()}
FO={}
for lam in ORB:
    C=[c for c in CASE if lam in CASE[c][2]]; fin=[c for c in C if False in DONE.get(c,())]; lp=[c for c in C if True in DONE.get(c,())]
    n=sum(v[0] for (k,l),v in LINES.items() if not l and any(c in C for c in k.split(','))); n1=sum(v[1] for (k,l),v in LINES.items() if l and any(c in C for c in k.split(',')))
    FO[lam]=[len(C),len(fin),n,len(lp),n1]
# 3. direct search with double and triple edges
DB={}
for l in open(F('direct.txt')):
    m=re.match(r'(tree|treeL|treeB|tree3B|loop|tree3|loop3|tree4)_([\d.]+)_(\d+)_(\d+)_(\d+): code 0 done',l)
    if m: DB.setdefault(tuple(map(int,m[2].split('.'))),{}).setdefault(m[1],[]).append((int(m[4]),int(m[5]),int(m[3])))
out={}
for lam in ORB: out[str(lam)]=dict(D=dimC(lam)//2,data=DATA[lam],folds=FO[lam],double={k:sorted(v for v in V if not any(w!=v and all(x>=y for x,y in zip(w,v)) for w in V)) for k,V in DB.get(lam,{}).items()})
SU={(l[0],)+tuple(l.split()[0][1:].split('s')) for l in open(F('su.txt')) if ' finished ' in l}; out['su']=['R'+r for r in sorted({x[1] for x in SU}) if all((k,r,str(n)) in SU for n in range(3,9) for k in 'RX')]
LP={}                                                             # closed loops with double edges: bounds -> ranks
for l in open(F('loops.txt')):
    m=re.match(r'D=(\d+) (\S+) nd=(\d+): finished',l)
    if m: LP.setdefault('%s, up to %s double edges'%(m[2],m[3]),[]).append(int(m[1]))
out['loops']={k:sorted(set(v)) for k,v in LP.items()}
U=[re.match(r'sp\(6\) (.*?): finished (\d+) quivers',l) for l in open(F('unitary/unitary.txt'))]; U={m[1]:int(m[2]) for m in U if m}      # trees of U(r) nodes
out['unitary']=[sum(v for k,v in U.items() if 'half-odd' not in k),sorted(U)]
out['folds_done']=sorted(c for c in DONE if False in DONE[c])
json.dump(out,open(os.path.join(H,'searches.json'),'w'),indent=0)
if __name__=='__main__':
    for lam in ORB if sys.argv[1:]==['show'] else ():
        x=out[str(lam)]; print(lam,x['D'],'| data',' '.join('%s%s:%s'%(d[1],d[2],d[5] if d[4] else 'open') for d in x['data']),'| foldings %d of %d cases, %d trees; %d with loops, %d'%(x['folds'][1],x['folds'][0],x['folds'][2],x['folds'][3],x['folds'][4]),'|',x['double'])
    al={d[0] for k,v in out.items() if k[0]=='(' for d in v['data']}; print(len(al),'data,',len([k for k in al if k in RT]),'finished')
