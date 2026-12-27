"""codimension-two singularities: of orbit closures (Kraft-Procesi) and of quivers (local rank-one analysis of the monopole formula)"""
import sys,os
from fractions import Fraction as Fr
from math import gcd
from itertools import product
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','..','so8_all_orbits'))
from jm import dimorb,partitions,ok
def kp(alg,lam):
    """set of types of the codimension-two slices of the orbit closure; e means A u A (non normal)"""
    N=sum(lam); D=dimorb(alg,lam)//2; out=set()
    for mu in partitions(N):
        if not ok(alg,mu) or dimorb(alg,mu)//2!=D-1: continue
        a=list(lam); b=list(mu)
        if any(sum(b[:i+1])>sum(a[:i+1]) for i in range(max(len(a),len(b)))): continue
        eps=alg                      # remove common rows and columns
        while a and b and a[0]==b[0]: a=a[1:]; b=b[1:]
        while len(a)==len(b): a=[x-1 for x in a if x>1]; b=[x-1 for x in b if x>1]; eps={'so':'sp','sp':'so'}[eps]
        a=tuple(a); b=tuple(b); n=sum(a)
        if eps=='sp' and a==(2,): t='A1'
        elif eps=='sp' and len(a)==1: t='D%d'%(n//2+1) if n>4 else 'A3'
        elif eps=='so' and len(a)==1: t='A%d'%(n-2)
        elif eps=='sp' and len(a)==2 and a[0]==a[1]: t='A%d'%(a[0]-2)
        elif eps=='so' and len(a)==2 and a[0]==a[1]: t='A%d'%(a[0]-1)+'e'
        else: raise ValueError((lam,mu,eps,a,b))
        out.add((t,mu))
    return out
AB={'-':(1,1,1),'=':(1,1,2),'>':(2,1,1),'<':(1,2,1),'>>':(3,1,1),'<<':(1,3,1)}
def lat_gen(w,Q,shifts):
    """positive generator of w(Lambda), Lambda = Z^R + shifts/Q"""
    g=Fr(0)
    vals=[Fr(x) for x in w]+[sum(Fr(x)*s for x,s in zip(w,sh))/Q for sh in shifts]
    for v in vals:
        v=abs(v)
        if v==0: continue
        if g==0: g=v
        else:
            d=g.denominator*v.denominator//gcd(g.denominator,v.denominator); g=Fr(gcd(int(g*d),int(v*d)),d)
    return g
# nodes with L >= 2 loops: A B C D = U(r) with 2..5 adjoints, E F G H = Sp(r) with 2..5 second antisymmetrics, I J K M = SO(2r) with 2..5 adjoints
LOOPS={}
for base,letters in (('u','ABCD'),('c','EFGH'),('d','IJKM')):
    for k,ch in enumerate(letters): LOOPS[ch]=(lambda x,base=base,k=k:(base,x[1],x[2],12+k))
def types(N,E,sh,Q=2):
    """N: (T,r,f[,loop]); E: (i,j,sym) or (i,j,a,b,mult); sh: list of copies (shift of every node)"""
    N=[LOOPS[x[0]](x) if x[0] in LOOPS else tuple(x)+(0,)*(4-len(x)) for x in N]; off=[0]
    for x in N: off.append(off[-1]+x[1])
    R=off[-1]; forms={}
    def add(w,c,root=None):
        w=tuple(w); i=next(k for k in range(R) if w[k]); s=w[i]; key=tuple(Fr(x)/s for x in w); c=c*abs(Fr(s)); a=forms.setdefault(key,[Fr(0),None]); a[0]+=c
        if root is not None: a[1]=root
    def e(k,v=1): x=[0]*R; x[k]=v; return x
    def comb(k,a,l,b): x=[0]*R; x[k]=a; x[l]+=b; return x
    for i,(T,r,f,loop) in enumerate(N):
        o=off[i]; U=T in 'ua'; adj=T=='a' or loop==1; L2=loop==2; pc=2*(loop-10)-2 if loop>=10 else 0 if adj or L2 else -2
        for a in range(r):
            if f: add(e(o+a),f)
            if T in 'cb': add(e(o+a),0 if adj else (-4 if T=='c' else -2),root=tuple(e(o+a)))
            for b in range(a+1,r):
                add(comb(o+a,1,o+b,-1),pc,root=tuple(comb(o+a,1,o+b,-1)))
                if not U: add(comb(o+a,1,o+b,1),pc,root=tuple(comb(o+a,1,o+b,1)))
    for x in E:
        if len(x)==3: i,j,s=x; a,b,m=AB[s]
        else: i,j,a,b,m=x
        uu=N[i][0] in 'ua' and N[j][0] in 'ua'
        for p in range(off[i],off[i+1]):
            for q in range(off[j],off[j+1]):
                add(comb(p,a,q,-b),m)
                if not uu: add(comb(p,a,q,b),m)
            if N[j][0]=='b': add(e(p),m*a)
        if N[i][0]=='b':
            for q in range(off[j],off[j+1]): add(e(q),m*b)
    S=[tuple(s[i] for i in range(len(N)) for _ in range(N[i][1])) for s in sh]
    out=set()
    for w,(c,root) in forms.items():
        g=lat_gen(w,Q,S); cH=c*g
        if root is None:
            if cH.denominator!=1 or cH<1: out.add('bad%s'%cH) if cH!=0 else None
            elif cH>1: out.add('A%d'%(cH-1))
        else:
            # beta: generator of Lambda on the line of the coroot direction
            v=[Fr(x) for x in root]; mn=None; G=[tuple([0]*R)]+S
            # Lambda is a union of cosets: find the smallest positive t with t*root in Lambda
            for num in range(1,4*Q+1):
                t=Fr(num,2*Q); p=[t*x for x in v]
                if any(all((x-Fr(s,Q)).denominator==1 for x,s in zip(p,sh_)) for sh_ in G): mn=t; break
            if sum(1 for x in root if x)==1 and N[[i for i in range(len(N)) if off[i]<=root.index(1)<off[i+1]][0]][0]=='b': pass
            k=1; nf=cH/2+2        # the lattice that counts is the projection w(Lambda), as for the other weights: the monopole operators of the other nodes are invertible there
            if nf in (0,1): continue
            if nf==2: out.add('A1')
            elif nf==3: out.add('A3')
            elif nf.denominator==1 and nf>3: out.add('D%d'%nf)
            else: out.add('odd%s'%nf)
    return out
if __name__=='__main__':
    sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','..','so5_to_so11_all_orbits'))
    import quivers
    bad=tot=0
    for r in quivers.load():
        K=kp('so',r['lam']); T={t.rstrip('e') for t,mu in K}
        for q in r['quivers']:
            if q['kind']=='third': continue
            tot+=1; t=types(q['N'],q['E'],q['sh'])
            if t!=T: bad+=1; print(r['lam'],'normal' if r['normal'] else 'NOT normal',sorted(K),'quiver',quivers.snodes(q['N']),'|',quivers.sedges(q['E']),'|',quivers.scopies(q['sh']),q['kind'],'gives',sorted(t))
    print(tot,'quivers,',bad,'disagree')
