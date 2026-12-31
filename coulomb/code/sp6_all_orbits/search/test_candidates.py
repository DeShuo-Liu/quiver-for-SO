"""Candidates of the search programs through t^6, t^8 and t^10, for every group of half-odd lattice copies, against the closures and covers that the line names; with the word all the rest is tested to
all orders.  usage: python3 test_candidates.py [all] files"""
import sys,os
import common
from hit12 import run,hits
from hits import test
if __name__=='__main__':
    for f in [a for a in sys.argv[1:] if a!='all']:
        L=[l.strip() for l in open(f) if l.strip()]; n=len(L); ok=0
        L=[l for l,H in zip(L,run(L,6)) if hits(l,H,6)] if L else []
        for l,H in zip(L,run(L,8) if L else []):
            h=hits(l,H,8)
            if h:
                ok+=1; print('   through t^8:',h,'|',l.split('|',1)[1],flush=True)
                if not hits(l,run([l],10)[0],10): print('   differs at t^10')
                elif 'all' in sys.argv: _,st,e=test(l); print('   to all orders:',e or 'no' if 'ok' in st else st,flush=True)
        print(os.path.basename(f),n,'candidates,',ok,'agree through t^8')
