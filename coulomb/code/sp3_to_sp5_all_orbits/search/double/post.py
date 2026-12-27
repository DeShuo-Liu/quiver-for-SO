"""candidates of treex / loopx -> series to x^K by gq, subgroups of the half-odd copies, codimension-two types, all orders"""
import sys,re,os,time
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','exact'))
from gqpy import *
from local2 import types,kp,LOOPS
KD={'-':(1,1,1),'=':(1,1,2),'>':(2,1,1),'<':(1,2,1),'R':(2,1,2),'L':(1,2,2),'Q':(1,1,4),'>>':(3,1,1),'<<':(1,3,1)}     # R, L: double edge counted twice; Q: ordinary edge counted four times
def conv(T,r,f):          # to gq nodes
    if T=='a': return ('u',r,f,1)
    if T=='e': return ('c',r,f,2)
    if T=='h': return ('d',r,f,1)
    if T in LOOPS: return LOOPS[T]((T,r,f))
    return (T,r,f,0)
def parse(l):
    who,n,e=[x.strip() for x in l.rstrip('\n').split('|')]
    N=[(m[1],int(m[2]),int(m[3] or 0)) for m in (re.match(r'([a-zA-Z])(\d+)(?:\[(\d+)\])?$',w) for w in n.split())]
    E=[(int(m[1]),int(m[3]),m[2]) for m in (re.match(r'(\d+)(R|L|Q|-|>>|<<|>|<|=)(\d+)$',w) for w in e.split())]
    return who.split(','),N,E
def comps(n,E):
    c=list(range(n))
    def f(x):
        while c[x]!=x: x=c[x]
        return x
    for i,j,s in E:
        if KD[s][0]==KD[s][1]: c[f(j)]=f(i)
    return [f(i) for i in range(n)]
def subgroups(k):
    S={(0,)}; ch=True
    while ch:
        ch=False
        for g in list(S):
            for x in range(1,2**k):
                if x not in g:
                    h=set(g)
                    for y in g: h.add(x^y)
                    h=tuple(sorted(h))
                    if h not in S: S.add(h); ch=True
    return sorted(S,key=lambda g:(len(g),g))
_SG={}
def SG(k):
    if k not in _SG: _SG[k]=subgroups(k)
    return _SG[k]
def sectors(N,E):
    c=comps(len(N),E); short=set()
    for i,j,s in E:
        a,b,_=KD[s]
        if a>b: short.add(c[j])
        if b>a: short.add(c[i])
    odd={c[i] for i,x in enumerate(N) if x[2]%2}; free=[r for r in sorted(set(c)) if r not in short and r not in odd]
    return [tuple(1 if c[i] in free and m>>free.index(c[i])&1 else 0 for i in range(len(N))) for m in range(2**len(free))]
def g(N,E): return [conv(*x) for x in N],[(i,j)+KD[s] for i,j,s in E]
def run(lines,K=4,verbose=False):
    """yields target,N,E,copies,number allowed"""
    J=[]
    for l in lines:
        who,N,E=parse(l); sh=sectors(N,E); J.append((who,N,E,sh))
    R=ser([g(N,E)+(sh,2) for who,N,E,sh in J],K,2); H=[]
    for (who,N,E,sh),r in zip(J,R):
        if isinstance(r[0],str): continue
        k=len(sh).bit_length()-1
        for w in who:
            t=series(w,K)
            for G in SG(k):
                if any(isinstance(r[x],str) for x in G): continue
                v=[sum(r[x][j] for x in G) for j in range(2*K+1)]
                if v[::2]==t and not any(v[1::2]): H.append((w,N,E,[sh[x] for x in G],len(sh)))
    if verbose: print('#   %d candidates, %d agree through x^%d'%(len(lines),len(H),K),flush=True)
    R=ev([g(N,E)+(sh,2) for w,N,E,sh,tot in H]); out=[]
    for (w,N,E,sh,tot),r in zip(H,R):
        if any(isinstance(x,str) for x in r): continue
        if tuple(sum(x[i] for x in r)%P for i in (0,1))==orbs(w): out.append((w,N,E,sh,tot))
    return out
def slices(w): lam=tuple(int(x) for x in w.split('_')[1].split('.')); return {t.rstrip('e') for t,mu in kp('sp' if w.startswith('sp') else 'so',lam)}
def txt(N,E,sh,tot): return '%s | %s | %s | %d of %d'%(' '.join('%s%d%s'%(T,r,'[%d]'%f if f else '') for T,r,f in N),' '.join('%d%s%d'%(i,s,j) for i,j,s in E),' '.join(''.join(map(str,s)) for s in sh),len(sh),tot)
def qtypes(N,E,sh):
    """the same as local2.types for these node and edge types, without the general lattice code"""
    o=set()
    for i,(T,r,f) in enumerate(N):
        if T in 'aeh' and r>1: o.add('A1')
        if T in LOOPS:
            if r>1: k=LOOPS[T]((T,r,f))[3]-9; o.add('A3' if k==3 else 'D%d'%k)
            T=LOOPS[T]((T,r,f))[0]
        if T in 'ce':
            if f%2: o.add('odd')
            elif f>=4:
                if any(x[i] for x in sh): o.add({4:'A1',8:'A3'}.get(f,'D%d'%(f//4+1) if f%4==0 else 'odd'))       # half-odd copies: weight 2m, f/2 of them
                else: o.add({4:'A1',6:'A3'}.get(f,'D%d'%(f//2)))
        else:
            if T=='b': raise ValueError
            if any(x[i] for x in sh):
                if f%2: o.add('odd')
                f//=2
            if f>1: o.add('A%d'%(f-1))
    for i,j,s in E:
        if KD[s][2]>1: o.add('A%d'%(KD[s][2]-1))
    return o
def gtypes(N,E,sh): n,e=g(N,E); return types(n,e,sh)
if __name__=='__main__':
    K=4
    for f in sys.argv[1:]:
        L=open(f).read().splitlines(); t=time.time(); n=0; res=[]
        for a in range(0,len(L),20000): res+=run(L[a:a+20000],K,True)
        with open(f.replace('.txt','')+'.hit','w') as o:
            for w,N,E,sh,tot in sorted(res,key=lambda x:(x[0],len(x[1]),str(x[1]))):
                ty=gtypes(N,E,sh); n+=1; o.write(w+' | '+txt(N,E,sh,tot)+' | '+','.join(sorted(ty))+(' ok' if ty==slices(w) else ' TYPES DIFFER')+'\n')
        print('# %s: %d candidates, %d equal to all orders, %.0fs'%(f,len(L),n,time.time()-t)); print(open(f.replace('.txt','')+'.hit').read(),end='')
