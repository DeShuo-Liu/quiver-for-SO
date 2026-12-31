"""Merges the output of all runs into matches.txt (trees) and loops.txt (quivers with one closed loop).  Every candidate is tested to all orders in t, only lattice copies
that the matter allows are used, and every quiver is written once.
  python3 collect12.py [folder ...]      folders with the output of run.sh (default out/): scan_*.txt first search, s_*.txt fast tree search, o_*.txt closed loops"""
import sys,glob,os; H=os.path.dirname(os.path.abspath(__file__)); sys.path.append(os.path.dirname(H))
import paths12,orbits12
from collect import first,fast                                               # ../../so5_to_so11_all_orbits/search
from quivers import snodes,sedges,scopies
if __name__=='__main__':
    D=sys.argv[1:] or [H+'/out']; F=lambda p:sorted(x for d in D for x in glob.glob(d+'/'+p) if os.path.getsize(x)); out={}; loops={}
    for f,files,to in ((first,F('scan_*.txt'),out),(fast,F('s_*.txt'),out),(fast,F('o_*.txt'),loops)):
        n=0
        for w,N,E,sh,box in f(files): to[' | '.join((w,snodes(N),sedges(E),scopies(sh)))+(' | box' if box else '')]=1; n+=1
        print(len(files),'files,',n,'matches,',len(to),'different so far')
    key=lambda l:(int(l[2:l.index('_')]),l)
    for name,to in (('matches.txt',out),('loops.txt',loops)):
        with open(H+'/'+name,'w') as f: f.write(''.join(x+'\n' for x in sorted(to,key=key)))
