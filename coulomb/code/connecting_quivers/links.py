"""The moves on larger pieces, as replacements inside a quiver with named fluxes (pieces.swap).  Names as in the note.
fm: formula (flevel.F); ren: {letter of the old piece: names of its fluxes in fm}; background fluxes are linear forms {name: coefficient}; tag: prefix of the names of the new fluxes."""
from pieces import *
def ab(z): return add(sc(z[0],H),sc(z[1],H)),add(sc(z[0],H),sc(z[1],-H))
def half(a): return sc(a,H)
OLD_TAIL={'p':('d',1,0),'q':('c',1,0),'r':('d',2,0)}; OLD_E=[('p','q','-'),('q','r','-')]                    # SO(2)_p - Sp(1)_q - SO(4)_r
def new_so6(tag,extra,edges):
    """SO(6)_x with its full tail Sp(2)-SO(4)-Sp(1)-SO(2) and more neighbours"""
    t,te=T6(tag); n=dict(t); n[tag+'x']=('d',3,0); n.update(extra); return n,te+[(tag+'y',tag+'x','-')]+edges
# ---------- move A2: so(6) = sl(4) on the tail, one flux c on the level so(6)
def A2(fm,ren,c,tag='U'):
    """SO(2)-Sp(1)-SO(4)-SO(4)-[c]   ->   U(1)-U(2)-U(3) => [c], unitary fluxes all in Z or all in Z+1/2"""
    o=dict(OLD_TAIL,z=('d',2,0)); n,ne=U4(tag); return swap(fm,ren,o,OLD_E+[('r','z','-'),('z','Z','-')],n,ne+[(tag+'f','Z','>')],{'Z':('o',[c])},{k:half(c) for k in n},True)
# ---------- moves T1-T4: triality of so(8) on the levels so(2),...,so(7), with fixed flux on the level so(8)
def T1(fm,ren,z,tag='T',sp=False):
    """SO(2)-Sp(1)-SO(4)-Sp(2)[1]-SO(5)-Sp(2)[1]-[z1,z2]   ->   SO(6)_x with tail and the neighbours Sp(1)_s, [a], [b];  a,b=(z1+-z2)/2.      sp: the same chain written with three nodes Sp(2)[2]"""
    a,b=ab(z); o=dict(OLD_TAIL,y=('c',2,2),b=('c',2,2),k=('c',2,2)) if sp else dict(OLD_TAIL,y=('c',2,1),b=('b',2,0),k=('c',2,1)); n,ne=new_so6(tag,{tag+'s':('c',1,0)},[(tag+'x',tag+'s','-'),(tag+'x','A','-'),(tag+'x','B','-')])
    return swap(fm,ren,o,OLD_E+[('r','y','-'),('y','b','-'),('b','k','-'),('k','Z','-')],n,ne,{'Z':('o',z),'A':('o',[a]),'B':('o',[b])},{k:a for k in n})
def T2(fm,ren,z,tag='T'):
    """SO(2)-Sp(1)-SO(4)-Sp(2)-SO(6)[2]-Sp(2)-[z1,z2]   ->   SO(6)_x with tail and the neighbours [b] and Sp(2)_s = [a]"""
    a,b=ab(z); o=dict(OLD_TAIL,y=('c',2,0),b=('d',3,2),k=('c',2,0)); n,ne=new_so6(tag,{tag+'s':('c',2,0)},[(tag+'x',tag+'s','-'),(tag+'s','A','='),(tag+'x','B','-')])
    return swap(fm,ren,o,OLD_E+[('r','y','-'),('y','b','-'),('b','k','-'),('k','Z','-')],n,ne,{'Z':('o',z),'A':('o',[a]),'B':('o',[b])},{k:a for k in n})
def T3(fm,ren,v,tag='T'):
    """SO(2)-Sp(1)-SO(4)-Sp(2)[2]-Sp(2)[2]-SO(4)-[v]   ->   SO(6)_x with tail, Sp(1)_s and => [v];  new fluxes all = v/2 or all = v/2+1/2 mod 1"""
    o=dict(OLD_TAIL,y=('c',2,2),k=('c',2,2),z=('d',2,0)); n,ne=new_so6(tag,{tag+'s':('c',1,0)},[(tag+'x',tag+'s','-'),(tag+'x','Z','>')])
    return swap(fm,ren,o,OLD_E+[('r','y','-'),('y','k','-'),('k','z','-'),('z','Z','-')],n,ne,{'Z':('o',[v])},{k:half(v) for k in n},True)
def T4(fm,ren,z,tag='T'):
    """SO(2)-Sp(1)-SO(4)-Sp(2)-SO(6)-SO(6)-[z1,z2]   ->   SO(6)_x with tail and Sp(3)_s = [a,b];  new fluxes all = a or all = a+1/2 mod 1"""
    a,b=ab(z); o=dict(OLD_TAIL,y=('c',2,0),b=('d',3,0),k=('d',3,0)); n,ne=new_so6(tag,{tag+'s':('c',3,0)},[(tag+'x',tag+'s','-'),(tag+'s','A','=')])
    return swap(fm,ren,o,OLD_E+[('r','y','-'),('y','b','-'),('b','k','-'),('k','Z','-')],n,ne,{'Z':('o',z),'A':('o',[a,b])},{k:a for k in n},True)
# ---------- moves E: the other end, seen from SO(6)_x or SU(4)_lambda(x)
def E1(fm,ren,x,tag='K'):
    """[x]-Sp(2)_s=Sp(1)_v-SO(2)_w   ->   [lambda]-U(3)=U(1)"""
    l=spin(x); n={tag+'c':('u',3,0),tag+'e':('u',1,0)}
    return swap(fm,ren,{'s':('c',2,0),'v':('c',1,0),'w':('d',1,0)},[('X','s','-'),('s','v','='),('v','w','-')],n,[('L',tag+'c','-'),(tag+'c',tag+'e','=')],{'X':('o',x),'L':('u',l)},{k:l[0] for k in n})
def E1c(fm,ren,x,w,tag='K'):
    """E1 at fixed flux w of the SO(2) node:  w = tr c - e  is replaced in all other terms"""
    l=spin(x); R={v:y for a,L in ren.items() for v,y in zip(names(a,len(L)),L)}; old=ren['s']+ren['v']
    T=[({R.get(k,k):v for k,v in f.items()},c,r) for f,c,r in piece({'s':('c',2,0),'v':('c',1,0)},[('X','s','-'),('s','v','='),('v','W','-')],{'X':('o',x),'W':('o',[{w:1}])})]
    cl=lambda T: {k:v for k,v in collect([t for t in T if any(k in old for k in t[0])]).items() if v[0] or v[1]}
    if cl(fm.T)!=cl(T): raise ValueError('pattern not found')
    c=names(tag+'c',3); e=tag+'e_0'; W={**{k:1 for k in c},e:-1}; rest=[]
    for f,k,r in fm.T:
        if any(y in old for y in f): continue
        g={y:v for y,v in f.items() if y!=w}; rest.append((add(g,sc(W,f[w])) if w in f else g,k,r))
    new=[t for t in piece({tag+'c':('u',3,0),tag+'e':('u',1,0)},[('L',tag+'c','-'),(tag+'c',tag+'e','=')],{'L':('u',l)}) if any(k in c+[e] for k in t[0])]; G=[]
    for g in fm.G:
        h={k:v for k,v in g.items() if k not in old+[w]}
        if not h: continue
        s=sum(Fr(a)*Fr(h.get(k,0)) for k,a in l[0].items()); assert (Fr(g.get(w,0))-2*s)%1==0; h.update({k:s for k in c+[e]}); G.append(h)
    return F([v for v in fm.V if v not in old+[w]]+c+[e],rest+new,G+[{k:1} for k in c+[e]],fm.N)
def E23(fm,ren,x,tag='J',triple=False):
    """E2: [x]-Sp(2)_v-{SO(4)-Sp(1)-SO(2)}          ->   [lambda]-U(4) => U(2)
       E3: [x]-Sp(3)_s=Sp(2)_v-{SO(4)-Sp(1)-SO(2)}   ->   [lambda]-U(5) => U(3) <= U(1)         the piece in braces sees the flux Z=(v1+v2,v1-v2), and the fluxes that are replaced are called Z"""
    l=spin(x); v=list(ab([{'Z_0':1},{'Z_1':1}])); o=dict(OLD_TAIL,Z=('c',2,0 if triple else 2)); oe=OLD_E+[('Z','r','-')]; sh={tag+'k':l[0],tag+'m':sc(l[0],2),tag+'e':l[0]}
    if triple: o['s']=('c',3,0); oe+=[('X','s','-'),('s','V','=')]; n={tag+'k':('u',5,0),tag+'m':('u',3,0),tag+'e':('u',1,0)}; ne=[('L',tag+'k','-'),(tag+'k',tag+'m','>'),(tag+'m',tag+'e','<')]
    else: oe+=[('X','V','-')]; n={tag+'k':('u',4,0),tag+'m':('u',2,0)}; ne=[('L',tag+'k','-'),(tag+'k',tag+'m','>')]
    return swap(fm,ren,o,oe,n,ne,{'X':('o',x),'V':('o',v),'L':('u',l)},{k:sh[k] for k in n})
def E2(fm,ren,x,M,tag='E'):
    """[x]-Sp(2)_v-Tail_M(z)   ->   [lambda]-U(4)-...-U(4) => U(2) (M odd)  or  [lambda]-U(4)-...-U(4)-{U(2),U(2)} (M even).    Z: the node Sp(2)[2] with the fluxes z=(v1+v2,v1-v2) of so(M), y0,y1,...: the next M-5 nodes Sp(2)[2]"""
    l=spin(x); ys=['y%d'%i for i in range(M-5)]; o=dict(OLD_TAIL,Z=('c',2,2),**{y:('c',2,2) for y in ys}); c=['Z']+ys+['r']; k=(M-3)//2 if M%2 else (M-4)//2; u=[tag+'k%d'%i for i in range(k)]; n={a:('u',4,0) for a in u}; n[tag+'m']=('u',2,0)
    ne=[('L',u[0],'-')]+[(u[i],u[i+1],'-') for i in range(k-1)]+[(u[-1],tag+'m','>' if M%2 else '-')]; sh={a:l[0] for a in u}; sh[tag+'m']=sc(l[0],2) if M%2 else l[0]
    if M%2==0: n[tag+'n']=('u',2,0); ne.append((u[-1],tag+'n','-')); sh[tag+'n']=l[0]
    return swap(fm,ren,o,OLD_E+[(c[i],c[i+1],'-') for i in range(len(c)-1)]+[('X','V','-')],n,ne,{'X':('o',x),'V':('o',list(ab([{'Z_0':1},{'Z_1':1}]))),'L':('u',l)},sh)
# ---------- changes of variables and of the lattice
def subst(fm,new,rule,inv):
    """change of flux variables: rule {old: form in new}, inv {new: form in old}"""
    T=[]
    for f,c,r in fm.T:
        g={}
        for k,v in f.items(): g=add(g,sc(rule[k],v) if k in rule else {k:v})
        T.append((g,c,r))
    G=[]
    for g in fm.G:
        h={k:v for k,v in g.items() if k not in rule}
        for n,f in inv.items():
            e=sum(Fr(c)*Fr(g.get(k,0)) for k,c in f.items())
            if e: h[n]=e
        G.append(h)
    return F([v for v in fm.V if v not in rule]+list(new),T,G,fm.N)
def congruence(fm,phi):
    """keeps only the fluxes with phi(flux) integer"""
    from normal_form import hnf
    import math
    den=12; V=fm.V; rows=hnf([[int(Fr(g.get(v,0))*den) for v in V] for g in fm.G]); val=[sum(Fr(phi.get(v,0))*Fr(x,den) for v,x in zip(V,r)) for r in rows]; q=1
    for x in val: q=q*x.denominator//math.gcd(q,x.denominator)
    n=len(rows); M=hnf([[q]+[0]*n]+[[int(val[i]*q)]+[int(i==j) for j in range(n)] for i in range(n)]); ker=[r[1:] for r in M if r[0]==0]
    G=[{v:Fr(sum(c*rows[i][j] for i,c in enumerate(k)),den) for j,v in enumerate(V)} for k in ker]; return F(V,fm.T,[{k:v for k,v in g.items() if v} for g in G],fm.N)
# ---------- so(4) = sl(2)+sl(2), consequences of move 1
def split4(fm,z,q,p,tag='S'):
    """SO(2)_p-Sp(1)_q-SO(4)_z   ->   two T[SU(2)] tails; afterwards the SO(4) flux is written as a=(z1+z2)/2, b=(z1-z2)/2 (names tag+'a_0', tag+'b_0', weights tag+'u_0', tag+'v_0')"""
    Z=[{z[0]:1},{z[1]:1}]; a,b=ab(Z); g=swap(fm,{'p':[p],'q':[q]},{'p':('d',1,0),'q':('c',1,0)},[('p','q','-'),('q','Z','-')],{tag+'u':('d',1,0),tag+'v':('d',1,0)},[(tag+'u','A','-'),(tag+'v','B','-')],{'Z':('o',Z),'A':('o',[a]),'B':('o',[b])},{tag+'u':a,tag+'v':b})
    A,B=tag+'a_0',tag+'b_0'; return subst(g,[A,B],{z[0]:{A:1,B:1},z[1]:{A:1,B:-1}},{A:a,B:b})
def fuse2(fm,a,b,u,v,tag='f'):
    """SO(2)_u-[a] and SO(2)_v-[b]   ->   SO(2)_w-Sp(1)_m-[a+b,a-b]"""
    return swap(fm,{'u':[u],'v':[v]},{'u':('d',1,0),'v':('d',1,0)},[('u','A','-'),('v','B','-')],{tag+'m':('c',1,0),tag+'w':('d',1,0)},[(tag+'m',tag+'w','-'),(tag+'m','C','-')],
        {'A':('o',[a]),'B':('o',[b]),'C':('o',[add(a,b),add(a,b,-1)])},{tag+'m':add(a,b),tag+'w':add(a,b)})
# ---------- fusion
def F6(fm,ren,r,tag='L',cond=None):
    """U(1)_h-U(2)_g-U(3)_f-Sp(2)_y-[r1,r2]   ->   two legs, with fluxes r1+r2 and r1-r2.  Each leg is written with three SO(2) fluxes u1,u2,u3 and one Sp(1)_m with flavours (u1+-u2)/2, (a+-u3)/2,
    so that the charges are visible: tr g, h+tr f-tr g, h-tr f are the sums of u1, u2, u3 over the two legs.   cond: form in the other fluxes; if given, h must be = cond mod 2"""
    n={}; ne=[]; bg={'R':('o',r)}; U=[{},{},{}]; cg=[]
    for k,a in (('a',add(r[0],r[1])),('b',add(r[0],r[1],-1))):
        t=tag+k; u=[{t+'%d_0'%i:1} for i in (1,2,3)]; M={t+'m_0':1}; p,q=half(add(u[0],u[1])),half(add(a,u[2]))
        bg['F'+k]=('o',[p,half(add(u[0],u[1],-1)),q,half(add(a,u[2],-1))]); n[t+'m']=('c',1,0); n.update({t+'%d'%i:('d',1,0) for i in (1,2,3)}); ne.append((t+'m','F'+k,'-'))
        U=[add(x,y) for x,y in zip(U,u)]; cg+=[add(M,p,-1),add(M,q,-1)]
    g=swap(fm,ren,{'h':('u',1,0),'g':('u',2,0),'f':('u',3,0),'y':('c',2,0)},[('h','g','-'),('g','f','-'),('f','y','-'),('y','R','-')],n,ne,bg,{}); g.G+=[{tag+'am_0':H},{tag+'bm_0':H}]
    for c in cg: g=congruence(g,c)
    if cond is not None: g=congruence(g,half(add(half(add(add(U[0],U[1]),U[2])),cond,-1)))
    return g
def F5(fm,ren,s,tag='L'):
    """[s1,s2]-Sp(2)_v-{SO(4)-Sp(1)-SO(2)}, the piece in braces sees Y=(v1+v2,v1-v2)   ->   two legs with five leaves, with fluxes s1+s2 and s1-s2.  Y are the fluxes that are replaced"""
    o=dict(OLD_TAIL,Y=('c',2,2)); n={}; ne=[]; bg={'S':('o',s),'V':('o',list(ab([{'Y_0':1},{'Y_1':1}])))}
    for k,a in (('a',add(s[0],s[1])),('b',add(s[0],s[1],-1))): bg['L'+k]=('o',[a]); t=tag+k; n.update({t+'4':('c',1,2),t+'3':('c',1,2),t+'2':('d',1,0)}); ne+=[('L'+k,t+'4','-'),(t+'4',t+'3','-'),(t+'3',t+'2','-')]
    return swap(fm,ren,o,OLD_E+[('Y','r','-'),('S','V','-')],n,ne,bg,{})
# ---------- identities that are used for one or two orbits
def S1(fm,ren,b,tag='g'):
    """U(3)_a with |3a_i-b_j|, the three 3a_i equal mod 3   ->   Sp(1)_c[2] (c integer), Sp(1)_e, SO(2)_w:  |c+-2e| + |c+-(e+r)| + |c+-(e-r)| + |w+-e|,  r=(b1-b2)/2"""
    a=ren['f']; new=[tag+'x_%d'%i for i in range(3)]; G={b[0]:Fr(1,6),b[1]:Fr(1,6)}; r={b[0]:H,b[1]:-H}; E={tag+'e_0':1}
    f=subst(fm,new,{x:add({y:1},G) for x,y in zip(a,new)},{y:add({x:1},G,-1) for x,y in zip(a,new)})
    for g in f.G: assert len({Fr(g.get(y,0))%1 for y in new})==1 and (3*Fr(g.get(new[0],0))-sum(Fr(c)*Fr(g.get(k,0)) for k,c in r.items()))%1==0
    return swap(f,{'f':new},{'f':('u',3,0)},[('f','P','>>')],{tag+'c':('c',1,2),tag+'e':('c',1,0),tag+'w':('d',1,0)},[(tag+'c',tag+'e','<'),(tag+'c','X','-'),(tag+'w',tag+'e','-')],{'P':('u',[r,sc(r,-1)]),'X':('o',[add(E,r),add(E,r,-1)])},{tag+'e':r,tag+'w':r})
def S2(fm,ren,r,tag='g'):
    """Sp(2)_y-SO(2)_u with |r_i+-2y_j|, y and u both integer or both half-odd   ->   SO(4)_s-SO(2)_h with flavours a,b=(r1+-r2)/2"""
    a,b=ab(r); n={tag+'s':('d',2,0),tag+'h':('d',1,0)}
    return swap(fm,ren,{'y':('c',2,0),'u':('d',1,0)},[('R','y','<'),('y','u','-')],n,[(tag+'s',tag+'h','-'),(tag+'s','A','-'),(tag+'s','B','-')],{'R':('o',r),'A':('o',[a]),'B':('o',[b])},{k:a for k in n})
def S3(fm,ren,m,tag='s'):
    """SO(4)=(a,b) with [m], = Sp(1)_c-SO(2)_w   ->   U(3)_f[2] => (G+m,G-m)"""
    A,B,M,G={'a_0':1},{'b_0':1},{m:1},{tag+'G_0':1}; bg={'R':('o',[add(A,B),add(A,B,-1)]),'M':('o',[M]),'P':('u',[add(G,M),add(G,M,-1)])}
    return swap(fm,ren,{'a':('c',1,0),'b':('c',1,0),'c':('c',1,0),'w':('d',1,0)},[('M','R','-'),('c','R','='),('c','w','-')],{tag+'f':('u',3,2),tag+'G':('u',1,0)},[(tag+'f','P','>')],bg,{tag+'G':M})
def S4(fm,ren,m1,m2,tag='s'):
    """[m1]-SO(4)=(a,b) => Sp(1)_e <= SO(4)=(c,d)-[m2]   ->   U(3)_f => Sp(2)_y-[m1+m2,m1-m2], f integer or half-odd"""
    A,B,C,D=[{k+'_0':1} for k in 'abcd']; M,N={m1:1},{m2:1}; bg={'R':('o',[add(A,B),add(A,B,-1)]),'S':('o',[add(C,D),add(C,D,-1)]),'M':('o',[M]),'N':('o',[N]),'Q':('o',[add(M,N),add(M,N,-1)])}
    return swap(fm,ren,{k:('c',1,0) for k in 'abcde'},[('M','R','-'),('N','S','-'),('R','e','>'),('S','e','>')],{tag+'y':('c',2,0),tag+'f':('u',3,0)},[(tag+'f',tag+'y','>'),(tag+'y','Q','-')],bg,{tag+'y':add(M,N)},[tag+'f'])
def S5(fm,ren,m1,m2,tag='s'):
    """Sp(2)_y with a loop, joined to SO(4)=(a,b) and SO(4)=(c,d); [m1]-SO(4)=(a,c), [m2]-SO(4)=(b,d)   ->   U(4)_f[2], Sp(2)_Y-[m1+m2,m1-m2], Sp(2)_Y-[n(f)], n(f)=(f1+f2-f3-f4,f1-f2+f3-f4,f1-f2-f3+f4)"""
    o={k:('c',1,0) for k in 'abcd'}; o['y']=('e',2,0); A,B,C,D=[{k+'_0':1} for k in 'abcd']; M,N={m1:1},{m2:1}; f=[{tag+'f_%d'%i:1} for i in range(4)]; pm=lambda x,y: ('o',[add(x,y),add(x,y,-1)])
    n=[add(add(f[0],f[1]),add(f[2],f[3]),-1),add(add(f[0],f[2]),add(f[1],f[3]),-1),add(add(f[0],f[3]),add(f[1],f[2]),-1)]
    return swap(fm,ren,o,[('y','R','-'),('y','S','-'),('M','U','-'),('N','V','-')],{tag+'f':('u',4,2),tag+'Y':('c',2,0)},[(tag+'Y','n','-'),(tag+'Y','Q','-')],{'R':pm(A,B),'S':pm(C,D),'U':pm(A,C),'V':pm(B,D),'M':('o',[M]),'N':('o',[N]),'Q':pm(M,N),'n':('o',n)},{tag+'Y':add(M,N)}),n
def A1split(fm,ren,n,tag=''):
    """move A1 when the SO(4) node is already split into Sp(1)_m, Sp(1)_k with the weights w,v"""
    M,N={'m_0':1},{'k_0':1}; w,we=U4(tag); lam=spin(n)
    return swap(fm,ren,{'m':('c',1,0),'k':('c',1,0),'w':('d',1,0),'v':('d',1,0),'y':('c',2,0)},[('m','w','-'),('k','v','-'),('y','Q','-'),('y','N','-')],w,we+[(tag+'f','L','-')],{'Q':('o',[add(M,N),add(M,N,-1)]),'N':('o',n),'L':('u',lam)},{a:lam[0] for a in w})
def S6(fm,ren,z,tag='s'):
    """Sp(1)_m-SO(4)-Sp(1)-SO(2) twice, the SO(4) nodes joined to [a] and [b], a,b=(z1+-z2)/2   ->   SO(3)_e-Sp(2)_y[1]-SO(6)_x-{Sp(1)_s ; Sp(2)_v-[z1,z2]}"""
    a,b=ab(z); o=dict(OLD_TAIL,m=('c',1,0),P=('d',1,0),Q=('c',1,0),R=('d',2,0)); n={tag+'e':('b',1,0),tag+'y':('c',2,1),tag+'x':('d',3,0),tag+'s':('c',1,0),tag+'v':('c',2,0)}
    return swap(fm,ren,o,OLD_E+[('P','Q','-'),('Q','R','-'),('r','m','-'),('R','m','-'),('r','A','-'),('R','B','-')],n,[(tag+'e',tag+'y','-'),(tag+'y',tag+'x','-'),(tag+'x',tag+'s','-'),(tag+'x',tag+'v','-'),(tag+'v','Z','-')],{'Z':('o',z),'A':('o',[a]),'B':('o',[b])},{})
