"""A normal form for monopole formulas.
form(N,E,sh): the monopole formula as data: lattice, function 2Delta = sum_h c_h |h(m)|, reflecting hyperplanes.  key() is an invariant of this data under linear changes of the
flux variables, so two quivers with different keys are really different and two with the same key are (up to a hash collision) the same formula term by term."""
import re,math,hashlib
P=(1<<61)-1
KP={'-':(1,1,1),'=':(1,1,2),'>':(2,1,1),'<':(1,2,1),'R':(2,1,2),'L':(1,2,2),'>>':(3,1,1),'<<':(1,3,1)}
def nodes(s): return [(m[1],int(m[2]),int(m[3] or 0)) for m in (re.match(r'([dbcuae])(\d+)(?:\[(\d+)\])?$',w) for w in s.split())]
def edges(s): return [(int(m[1]),int(m[3]),m[2]) for m in (re.match(r'(\d+)(-|>>|<<|>|<|=|R|L)(\d+)$',w) for w in s.split())]
def copies(s): return [tuple(int(x) for x in w) for w in s.split()]
def hnf(M):
    M=[r[:] for r in M]; n=len(M[0]); out=[]
    for c in range(n):
        while True:
            Q=[r for r in M if r[c]]
            if len(Q)<=1: break
            p=min(Q,key=lambda r:abs(r[c]))
            for r in M:
                if r is not p and r[c]:
                    q=r[c]//p[c]
                    for k in range(n): r[k]-=q*p[k]
        Q=[r for r in M if r[c]]
        if Q: p=Q[0]; M=[r for r in M if r is not p and any(r)]; out.append(p if p[c]>0 else [-x for x in p])
        else: M=[r for r in M if any(r)]
    return out
def terms(N,E):
    """list of (vector on the fluxes, coefficient in 2Delta, is it a root)"""
    off=[];k=0
    for T,r,f in N: off.append(k);k+=r
    D=k;L=[]
    def v(*a):
        z=[0]*D
        for i,x in a: z[i]+=x
        return tuple(z)
    for (T,r,f),o in zip(N,off):
        for a in range(r):
            for b in range(a+1,r):
                x=[v((o+a,1),(o+b,-1))]+([v((o+a,1),(o+b,1))] if T not in 'ua' else [])
                for y in x: L.append((y,0 if T=='a' else -2+(2 if T=='e' else 0),1))
            if T=='c' or T=='e': L.append((v((o+a,2)),-2,1))
            if T=='b': L.append((v((o+a,1)),-2,1))
            if f: L.append((v((o+a,1)),f,0))
    for i,j,s in E:
        a,b,c=KP[s];T,r,_=N[i];U,p,_=N[j];uu=T in 'ua' and U in 'ua'
        for x in range(r):
            for y in range(p):
                L.append((v((off[i]+x,a),(off[j]+y,-b)),c,0))
                if not uu: L.append((v((off[i]+x,a),(off[j]+y,b)),c,0))
        if T=='b': L+= [(v((off[j]+y,b)),c,0) for y in range(p)]
        if U=='b': L+= [(v((off[i]+x,a)),c,0) for x in range(r)]
    return D,L
def form(N,E,sh=None,even=None,shifts=None):
    """even: list of nodes whose fluxes have an even total sum; shifts: more lattice vectors (fractions)"""
    D,L=terms(N,E);own=[i for i,(T,r,f) in enumerate(N) for _ in range(r)]
    G=[[int(i==j)*6 for i in range(D)] for j in range(D)]
    if even is not None:
        o=[i for i in range(D) if own[i] in even]; G=[g for i,g in enumerate(G) if i not in o]+[[6*(int(k==o[0])-int(k==x)) for k in range(D)] for x in o[1:]]+[[12*int(k==o[0]) for k in range(D)]]
    for s in sh or []:
        if any(s): G.append([3*s[own[i]] for i in range(D)])
    for s in shifts or []: G.append([int(6*x) for x in s])
    B=hnf(G); assert len(B)==D
    H={}
    for y,c,root in L:
        w=[sum(a*b for a,b in zip(y,g)) for g in B]
        if any(x%6 for x in w):                                                  # box on a half-odd node: charge 2 and half as many fields
            if root or c%2: raise ValueError('charge not integral')
            w=[2*x for x in w]; c//=2
            if any(x%6 for x in w): raise ValueError('charge not integral')
        w=[x//6 for x in w]; g=0
        for x in w: g=math.gcd(g,x)
        if g==0: continue
        w=[x//g for x in w]
        if next(x for x in w if x)<0: w=[-x for x in w]
        h=H.setdefault(tuple(w),[0,0]); h[0]+=c*g; h[1]|=root
    return D,{w:tuple(h) for w,h in H.items() if h[0] or h[1]}
def h64(x): return int.from_bytes(hashlib.blake2b(repr(x).encode(),digest_size=8).digest(),'big')
def key(fm):
    D,H=fm; W=list(H); lab=[H[w] for w in W]; wt=[h64(('w',l))%1000003+1 for l in lab]
    Q=[[sum(t*w[i]*w[j] for t,w in zip(wt,W))%P for j in range(D)]+[int(i==j) for j in range(D)] for i in range(D)]; det=1
    for c in range(D):
        p=next((r for r in range(c,D) if Q[r][c]%P),None)
        if p is None: return ('degenerate',D,tuple(sorted(lab)))
        if p!=c: Q[c],Q[p]=Q[p],Q[c]; det=-det
        det=det*Q[c][c]%P; iv=pow(Q[c][c],P-2,P); Q[c]=[x*iv%P for x in Q[c]]
        for r in range(D):
            if r!=c and Q[r][c]: z=Q[r][c]; Q[r]=[(x-z*y)%P for x,y in zip(Q[r],Q[c])]
    I=[q[D:] for q in Q]; n=len(W)
    X=[[sum(I[i][j]*w[j] for j in range(D) if w[j])%P for i in range(D)] for w in W]
    G=[[pow(sum(w[i]*x[i] for i in range(D) if w[i])%P,2,P) for x in X] for w in W]
    col=[h64((lab[i],G[i][i])) for i in range(n)]
    for _ in range(3): col=[h64((col[i],sorted((col[j],G[i][j]) for j in range(n) if j!=i))) for i in range(n)]
    return (D,n,det%P,h64(tuple(sorted(col))))
