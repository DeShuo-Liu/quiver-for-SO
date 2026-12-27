"""searches.json from the logs of the searches (search/gauge/logs): numbers of different quivers tested, for the table of the orbits without a quiver"""
import json,os,re,sys,glob
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); sys.path.insert(1,os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from dual_partitions import dimC,runs,runname
import quivers
OPEN={str(r['lam']) for r in quivers.load() if not r['quivers']}     # orbits without a quiver
H=os.path.dirname(os.path.abspath(__file__)); LOGS=os.path.join(H,'..','search','gauge','logs')
def lines(f): return {l.split()[0]:l for l in open(os.path.join(LOGS,f)) if l.strip()}
RT=lines('runs.txt')
FOLDS={}                                                          # case -> [foldings that are trees, with one closed loop] from the finished runs of foldings.cpp
for l in open(os.path.join(LOGS,'folds.txt')):
    m=re.match(r'([FL])(\d+)\S* case (\S+) trees (\d+) with a loop in a branch (\d+) on the cycle (\d+)',l)
    if m:
        for c in m[3].split(','): x=FOLDS.setdefault(c,[None,None]); x[0]=int(m[4]); x[1]=int(m[5])+int(m[6]) if m[1]=='L' else x[1]
def run(k):
    """[finished, number, candidates through t^4] of a run of exact12.  It builds every quiver about twice, once for every centre (0.41 - 0.57 different ones per quiver built in the six cases that were
    counted), so the number is half of the number built"""
    m=re.search(r'finished trees (\d+) with a loop in a branch (\d+) .*?on the cycle (\d+) (?:.* )?candidates (\d+)',RT.get(runname(k),'')); return [True,(int(m[1])+int(m[2])+int(m[3]))//2,int(m[4])] if m else [False,0,0]
K=runs(); RUN={k:run(k) for k in sorted(K)}; OP=[k for k in RUN if any(str(l) in OPEN for l,w in K[k])]        # OP: runs for the orbits without a quiver
T4=sum(RUN[k][2] for k in OP); T0=sum(RUN[k][1] for k in OP if RUN[k][0])
T8=sum(int(x) for x in re.findall(r', (\d+) agree through t\^8',open(os.path.join(LOGS,'hits_open.log')).read()))      # output of hit12.py for the candidates of OP
NEAR={}                                                           # foldings that agree with an orbit without a quiver, or with a cover of it, through t^8 but not at t^10
L=open(os.path.join(LOGS,'hits_folds.log')).read().splitlines()
for a,b in zip(L,L[1:]):
    m=re.search(r"through t\^8: \[\('(sp\d_([\d.]+)(?:~\w+)*)'",a)
    if m and b.strip()=='differs at t^10' and str(tuple(int(x) for x in m[2].split('.'))) in OPEN: NEAR[m[1]]=NEAR.get(m[1],0)+1
CV={(2,2,1,1):'2 quivers for the double cover',(4,2):'1 quiver for the double cover',(2,2,1,1,1,1):'3 quivers for the double cover',(2,2,2,2):'2 quivers for the double cover',
    (4,2,1,1):'2 quivers for the double cover (in the note)',(2,)*2+(1,)*6:'3 quivers for the double cover',(2,2,2,2,1,1):'1 quiver for the double cover',(4,2,1,1,1,1):'the ring of the note'}      # from the all-orders tests
sys.path.insert(1,os.path.join(H,'..','search','gauge'))
import parents
F={}                                                              # orbit -> for the larger quivers of the three kinds: cases, finished, finished with one loop, foldings tested
FN=0                                                              # foldings tested for the orbits without a quiver
for k,v in parents.cases(parents.ALL).items():
    t,c=FOLDS.get(k[0],[None,None]); FN+=(t or 0)+(c or 0) if any(str(a) in OPEN for a,b in v) else 0
    for l in sorted({str(a) for a,b in v}): x=F.setdefault(l,{}).setdefault(k[0][:2],[0]*4); x[0]+=1; x[1]+=t is not None; x[2]+=c is not None; x[3]+=(t or 0)+(c or 0)
from check_foldings import covered
FH={}                                                             # quivers of the list that are foldings of one of the cases
for l,k,cp,D,h,fl,c in covered():
    if c: FH.setdefault(str(l),[]).append(k)
DB={'(6,)':['40/5','24/3'],'(4, 2, 2)':['8/2','--'],'(6, 1, 1)':['8/2','--'],'(4, 4)':['8/2','6/0'],'(6, 2)':['4/2','--'],'(8,)':['8/1','--'],
 '(4, 1, 1, 1, 1, 1, 1)':['8/3','--'],'(4, 2, 1, 1, 1, 1)':['6/1','--'],'(3, 3, 2, 1, 1)':['6/1','--'],'(4, 2, 2, 1, 1)':['4/1','--'],'(3, 3, 2, 2)':['4/1','--'],'(6, 1, 1, 1, 1)':['4/1','--'],
 '(4, 2, 2, 2)':['2/1','--'],'(4, 4, 1, 1)':['2/1','--'],'(4, 3, 3)':['2/1','--'],'(6, 2, 1, 1)':['4/1','--'],'(4, 4, 2)':['2/1','--'],'(6, 2, 2)':['2/1','--'],'(5, 5)':['2/1','--'],'(8, 1, 1)':['4/1','--'],
 '(6, 4)':['2/1','--'],'(8, 2)':['--','--'],'(10,)':['2/1','--']}
json.dump({'runs':{runname(k):v[:2] for k,v in RUN.items()},'left':[[runname(k),[[str(l),w] for l,w in K[k]]] for k in OP if not RUN[k][0]],'t0':T0,'t4':T4,'t8':T8,'cover':{str(k):v for k,v in CV.items()},'fold':F,'foldn':FN,'near':NEAR,'foldhit':FH,'double':DB,
  'Z2':{'(4, 2, 1, 1, 1, 1)':True,'(4, 4, 1, 1)':True,'(6, 2, 1, 1)':True}},open(os.path.join(H,'searches.json'),'w'),indent=0)
for k in RUN: print(runname(k),RUN[k],K[k])
for k,v in F.items(): print(k,v)
print('open orbits: %d runs, %.0f million, %d through t^4, %d through t^8'%(len(OP),T0/1e6,T4,T8))
