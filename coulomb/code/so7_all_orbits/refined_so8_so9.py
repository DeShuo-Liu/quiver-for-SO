"""The symmetry check of so7_refined.py for the quivers of the so(8) and so(9) notes, read from ../so8_all_orbits/so8_all.py and ../so9_all_orbits/so9_all.py.
usage: refined_so8_so9.py K8 K9   (compare through t^(2 K8) and t^(2 K9))"""
import sys,os,time,importlib.util
from multiprocessing import Pool
import so7_refined as R
H=os.path.dirname(os.path.abspath(__file__))
def load(folder,name):
    d=os.path.join(H,'..',folder); sys.path.insert(0,d); sp=importlib.util.spec_from_file_location(name,os.path.join(d,name+'.py')); m=importlib.util.module_from_spec(sp); sp.loader.exec_module(m); sys.path.pop(0); return m
def job(a):
    lam,s,q,e,opt,K=a; ch,cur,im,ok=R.refined(lam,q,e,opt,K)
    return lam,s,'charged nodes %d, %d currents: %s; refined series %s'%(len(ch),sum(cur.values()),'roots' if im else 'NOT the roots of so(%d)'%sum(lam),('AGREES' if ok else 'DIFFERS')+' through t^%d'%(2*K))
if __name__=='__main__':
    K8,K9=int(sys.argv[1]),int(sys.argv[2]); m8=load('so8_all_orbits','so8_all'); m9=load('so9_all_orbits','so9_all'); J=[]
    for l,n,q,e,o in m8.TABLE+m8.MORE: J.append((l,m8.show(q,e),q,e,{k:v for k,v in o.items() if k in ('shifts','common')},K8))
    for l,q,e,o in m9.TABLE: e=e or '-'*(len(q)-1); J.append((l,m9.show(q,e),q,[(i,i+1,k) for i,k in enumerate(e)],o,K9))
    with Pool(4) as p:
        for l,s,r in p.imap(job,J): print('%-8s %-82s %s'%(''.join(map(str,l)),s,r),flush=True)
