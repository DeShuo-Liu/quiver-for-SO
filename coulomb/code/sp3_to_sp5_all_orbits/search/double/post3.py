"""like post2.py for quivers with triple edges: '>>', '<<'.  Copies: integer and half-odd fluxes on which all weights are integers (box on a half-odd node even); a triple edge ties the
two ends, a double edge asks for integers at its short end.  Every group of copies is tested to all orders at two points mod 2^61-1."""
import sys,time
from post import *
import post
KD.update({'>>>':(4,1,1),'<<<':(1,4,1)}); EK.update({'>>>':(4,1,1),'<<<':(1,4,1)})
def parse(l):
    who,n,e=[x.strip() for x in l.rstrip('\n').split('|')[:3]]
    N=[(m[1],int(m[2]),int(m[3] or 0)) for m in (re.match(r'([a-zA-Z])(\d+)(?:\[(\d+)\])?$',w) for w in n.split())]
    return who.split(','),N,[(int(m[1]),int(m[3]),m[2]) for m in (re.match(r'(\d+)(R|L|Q|-|>>>|<<<|>>|<<|>|<|=)(\d+)$',w) for w in e.split())]
def sectors3(N,E):
    n=len(N); rows=[]                                          # linear conditions mod 2 on the shift vector
    out=[tuple([0]*n)]; nb=[[] for _ in range(n)]
    for i,j,s in E: a,b,_=KD[s]; rows.append((i,a%2,j,b%2))
    for i,x in enumerate(N):
        if x[2]%2: rows.append((i,1,i,0))
    # solve by linear algebra over F2
    M=[(1<<i if a else 0)^(1<<j if b else 0) for i,a,j,b in rows]; piv={}
    for r in M:
        while r:
            h=r.bit_length()-1
            if h in piv: r^=piv[h]
            else: piv[h]=r; break
    free=[i for i in range(n) if i not in piv]; S=[]
    for m in range(1<<len(free)):
        v=0
        for k,i in enumerate(free):
            if m>>k&1: v|=1<<i
        for h in sorted(piv):
            if bin(piv[h]&v&~(1<<h)).count('1')%2: v|=1<<h
            else: v&=~(1<<h)
        S.append(tuple(v>>i&1 for i in range(n)))
    S.sort(); assert all(all((KD[s][0]*z[i]+KD[s][1]*z[j])%2==0 for i,j,s in E) for z in S); 
    # order as a group: index xor = sum
    B=[]; span=[tuple([0]*n)]
    for z in S:
        if z not in span: B.append(z); span+=[tuple((a+b)%2 for a,b in zip(z,y)) for y in span]
    return span
def test(lines,names=None,chunk=4000):
    out=[]
    for a in range(0,len(lines),chunk):
        J=[]
        for l in lines[a:a+chunk]: who,N,E=parse(l); J.append((names or who,N,E,sectors3(N,E)))
        R=ev([g(N,E)+(sh,2) for who,N,E,sh in J])
        for (who,N,E,sh),r in zip(J,R):
            for G in SG(len(sh).bit_length()-1):
                if any(isinstance(r[x],str) for x in G): continue
                v=tuple(sum(r[x][i] for x in G)%P for i in (0,1))
                for w in who:
                    if orbs(w)==v: out.append((w,N,E,[sh[x] for x in G],len(sh)))
    return out
if __name__=='__main__':
    for f in sys.argv[1:]:
        L=[l for l in open(f).read().splitlines() if '>>' in l or '<<' in l]; t=time.time(); res=test(L) if L else []
        with open(f.replace('.txt','')+'.hit3','w') as o:
            for w,N,E,sh,tot in res: o.write(w+' | '+txt(N,E,sh,tot)+'\n')
        print('# %s: %d with triple edges, %d equal to all orders, %.0fs'%(f,len(L),len(res),time.time()-t),flush=True)
        for w,N,E,sh,tot in res: print(w+' | '+txt(N,E,sh,tot))
