"""Merges the output of all runs (out/scan_*.txt of the first search, out/s_*.txt of the fast tree search) into matches.txt.  Every candidate is tested to all orders in t,
only lattice copies that the matter allows are used, and every quiver is written once."""
import sys,glob,os; H=os.path.dirname(os.path.abspath(__file__)); sys.path.append(os.path.dirname(H))
import paths
from ao import run,orb,P
from canon import parse as scanparse                                         # these two are in ../../so8_all_orbits/search
from forms import comps,allowed
from testout import test
from quivers import snodes,sedges,scopies
def target(name): return orb(tuple(int(x) for x in name.split('_')[1].split('.')))
def first(files):
    J=[];K=[]
    for f in files:
        for l in open(f):
            if not l.startswith('HIT'): continue
            o,name,N,E,lat=scanparse(l); co,m=comps(len(N),E)
            for L in lat.replace('} {','}|{').split('|'):
                S=[int(x) for x in L.strip('{} ').split(',')]; sh=[tuple((v>>co[i])&1 for i in range(len(N))) for v in S]
                if not all(allowed(N,E,s) for s in sh): continue
                ed=[(i,j,s) for i,s,j in E]; J.append((N,ed,sh,(0,))); K.append((name,N,ed,sh))
    for (name,N,E,sh),r in zip(K,run(J)):
        if all(x is not None for x in r) and tuple(sum(x[0][i] for x in r)%P for i in (0,1))==target(name): yield name,N,E,sh,False
def fast(files):
    for f in files:
        for w,N,E,sh,t in test(open(f).read().splitlines()): yield w,N,E,sh,any(s[i] and N[i][2] for s in sh for i in range(len(N)))
if __name__=='__main__':
    out={}
    for name,files in ((first,sorted(glob.glob(H+'/out/scan_*.txt'))),(fast,sorted(glob.glob(H+'/out/s_*.txt')))):
        n=0
        for w,N,E,sh,box in name(files): out[' | '.join((w,snodes(N),sedges(E),scopies(sh)))+(' | box' if box else '')]=1; n+=1
        print(len(files),'files,',n,'matches,',len(out),'different so far')
    key=lambda l:(int(l[2:l.index('_')]),l)
    with open(H+'/matches.txt','w') as f: print('\n'.join(sorted(out,key=key)),file=f)
