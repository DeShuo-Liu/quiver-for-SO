"""(2^4,1^(N-8)) of so(N), N>=9: from the chain of rule 1 to the quiver of rule 2, one step at a time.
left   T1 (N>=12), T3 (N=11), A1 (N=10), A2 (N=9): the left end of the chain becomes U(1)-U(2)-U(3)-U(4)[1] (or U(1)-U(2)-U(3)), joined by the edge K to the next chain node
D      K - Sp(2)[2] - Sp(2)[2] - [y]   ->   U(4) - K - [y]                 two chain nodes become one U(4) node
D'     K - Sp(2)[2] - SO(4) - [m]      ->   U(4) => [m]                    the same step if the next node has rank one: here the double edge appears
end    basic moves"""
import sys; sys.dont_write_bytecode=True
from chains import *; from joined import joined
def xof(k): return [add(add(sc(k[0],H*a),sc(k[1],H*b)),add(sc(k[2],H*c),sc(k[3],H*d))) for a,b,c,d in ((1,1,-1,-1),(1,-1,1,-1),(1,-1,-1,1))]
def swap4(fm,ren,old,oe,bg,x,tag,kterms,par):
    """the old piece (checked) is replaced by a node U(4)_k joined to lambda(x), with the extra terms kterms(k).  par: form that must be = x(k) mod 1, or None (then k is any point of lambda(x)+Z^4)"""
    R={v:w for a,L in ren.items() for v,w in zip(names(a,len(L)),L)}; oldv=list(R.values()); T=[({R.get(k,k):v for k,v in f.items()},c,r) for f,c,r in piece(old,oe,bg)]
    cl=lambda T: {k:v for k,v in collect([t for t in T if any(k in oldv for k in t[0])]).items() if v[0] or v[1]}
    if cl(fm.T)!=cl(T): raise ValueError('pattern not found')
    l=spin(x); nv=names(tag,4); k=[{v:1} for v in nv]; new=[t for t in piece({tag:('u',4,0)},[('L',tag,'-')],{'L':('u',l)}) if any(v in nv for v in t[0])]+kterms(k); G=[]
    ev=lambda f,g: sum(Fr(c)*Fr(g.get(v,0)) for v,c in f.items())
    for g in fm.G:
        h={v:c for v,c in g.items() if v not in oldv}
        if not h: continue
        s=[ev(a,h) for a in l]; d=0
        if par is not None: d=(2*(ev(par,h)-ev(x[0],h)))%2; assert d in (0,1)
        h.update({nv[0]:s[0]+d,nv[1]:s[1],nv[2]:s[2],nv[3]:s[3]}); G.append(h)
    U=[(1,-1,0,0),(0,1,-1,0),(0,0,1,-1),(1,1,0,0) if par is not None else (1,0,0,0)]
    return F([v for v in fm.V if v not in oldv]+nv,[t for t in fm.T if not any(v in oldv for v in t[0])]+new,G+[{v:Fr(c) for v,c in zip(nv,u) if c} for u in U],fm.N)
pm=lambda A,B,a=1: [(add(sc(p,a),q,s),1,0) for p in A for q in B for s in (1,-1)]
VZ=lambda: list(ab([{'Z_0':1},{'Z_1':1}]))
def D(fm,z,w,x,y,tag):
    f=swap4(fm,{'Z':z,'w':w},{'Z':('c',2,2),'w':('c',2,2)},[('X','V','-'),('Z','w','-'),('w','Y','-')],{'X':('o',x),'V':('o',VZ()),'Y':('o',y)},x,tag,lambda k: pm(xof(k),ab(y)),ab(y)[0]); return f,xof([{v:1} for v in names(tag,4)])
def D1(fm,z,u,x,m,tag):
    f=swap4(fm,{'Z':z,'u':u},{'Z':('c',2,2),'u':('d',2,0)},[('X','V','-'),('Z','u','-'),('u','M','-')],{'X':('o',x),'V':('o',VZ()),'M':('o',[m])},x,tag,lambda k: pm(xof(k),[m],2),None); return f,xof([{v:1} for v in names(tag,4)])
def chain(N):
    """gaps 2..N-2 of (2^4,1^(N-8)); node i of the list is the gap i+2"""
    nd=['d1','c1','d2']+['c2[2]']*(N-9)+['d2','c1','d1']; return {'nodes':' '.join(nd),'edges':' '.join('%d-%d'%(i,i+1) for i in range(N-4)),'copies':'0'*(N-3)}
def rule2(N):
    n=N//2
    if N==9: return {'nodes':'u1 u2 u3 u2[1]','edges':'0-1 1-2 2>3','copies':'0000'}
    if N==10: return {'nodes':'u1 u2 u3 u2[1] u2[1]','edges':'0-1 1-2 2-3 2-4','copies':'00000'}
    k=(n-1 if N%2 else n-2); u=['u1','u2','u3','u4[1]']+['u4']*(k-4); e=['%d-%d'%(i,i+1) for i in range(k-1)]
    return {'nodes':' '.join(u+(['u2'] if N%2 else ['u2','u2'])),'edges':' '.join(e+(['%d>%d'%(k-1,k)] if N%2 else ['%d-%d'%(k-1,k),'%d-%d'%(k-1,k+1)])),'copies':'0'*(k+(1 if N%2 else 2))}
def ladder(N):
    q=chain(N); f=quiver(q); g=lambda gap: fx(q,gap-2); G=lambda gap: [{v:1} for v in g(gap)]; L=[]; st=lambda nm: L.append((nm,f))
    if N==9: f=A2(f,dict(p=g(2),q=g(3),r=g(4),z=g(5)),G(6)[0]); st('A2'); return L
    if N==10: f=A1(f,dict(p=g(2),q=g(3),r=g(4),y=g(5)),G(6)+[{}],'A'); st('A1'); return L
    if N==11: f=T3(f,dict(p=g(2),q=g(3),r=g(4),y=g(5),k=g(6),z=g(7)),G(8)[0]); st('T3'); f=A1(f,T6R,X,'A'); st('A1'); return L
    f=T1(f,dict(p=g(2),q=g(3),r=g(4),y=g(5),b=g(6),k=g(7)),G(8),'T',True); st('T1'); x=X; i=8
    while N-i>4:
        if N-i==5: f,x=D1(f,g(i),g(i+1),x,G(i+2)[0],'k%d'%i); st("D'"); break
        f,x=D(f,g(i),g(i+1),x,G(i+2),'k%d'%i); st('D'); i+=2
    f=A1(f,T6R,X,'A'); st('A1'); return L
if __name__=='__main__':
    for N in [int(a) for a in sys.argv[1:]] or range(9,21):
        L=ladder(N); e=joined(L[-1][1].theory(),theory(rule2(N)),60); print('so(%d) (2^4,1^%d)  chain -> %s -> basic moves %s = rule 2  %s'%(N,N-8,' -> '.join(a for a,_ in L),e,'(double edge)' if N%2 else '(fork)'),flush=True)
