"""Symmetry check of the quivers in forms.txt that agree with an orbit: are the operators at t^2 the roots of so(8)?"""
import sys,os; H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H,os.path.join(H,'..')]; sys.path.append(os.path.join(H,'..','..','so7_all_orbits'))
from canon import parse,canon
from forms import comps
from so7_refined import refined                                  # in ../../so7_all_orbits
from so8_all import show,hilb,hseries
from collections import defaultdict
from multiprocessing import Pool
def job(a):
    name,N,E,sh=a; lam=tuple(int(x) for x in name.split('_')[1].split('.')); ed=[(i,j,s) for i,s,j in E]
    try:
        if hilb(N,ed,8,sh)!=list(hseries('so',lam,8)): return None
    except AssertionError: return None
    ch,cur,im,ok=refined(lam,N,ed,dict(shifts=sh),3); return name,show(N,ed),sh,len(ch),dict(cur),im,ok
if __name__=='__main__':
    J=[]
    for l in open(sys.argv[1]):
        if l.startswith('HIT'):
            o,name,N,E,lat=parse(l); co,m=comps(len(N),E)
            for L in lat.replace('} {','}|{').split('|'): J.append((name,N,E,[tuple((v>>co[i])&1 for i in range(len(N))) for v in [int(x) for x in L.strip('{} ').split(',')]]))
    good=bad=0
    with Pool(4) as p:
        for r in p.imap(job,J):
            if r is None: continue
            name,s,sh,n,cur,im,ok=r
            if im is None or not ok: bad+=1; print('%-15s %-70s %s  charged nodes %d  %s'%(name,s,sh,n,'WRONG SYMMETRY %s'%cur if im is None else 'refined series DIFFERS'),flush=True)
            else: good+=1
    print(good,'quivers have the right symmetry and refined series,',bad,'do not')
