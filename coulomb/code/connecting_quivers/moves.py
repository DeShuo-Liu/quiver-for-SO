"""Local moves on monopole formulas.
A theory is (D,H): fluxes m in Z^D, 2 Delta = sum_h c_h |h(m)|, H = {primitive covector h: (c_h, is h a root)} as in normal_form.form.
move1     Sp(1) with three flavours (fluxes n1,n2,n3)            <->  U(1) with four flavours (spinor weights of n)          so(6) = sl(4)
move2     Sp(1) with four flavours (n1..n4)                       ->   the same with the triality images of n                so(8)
move3     Sp(1) with two flavours and one of charge 2 (a; n3,n4)  ->   permutations of (a, n3+n4, n3-n4)                      the twisted version of move2"""
import math,itertools
from fractions import Fraction as Fr
from flint import fmpq_mat,fmpz_mat,fmpq,fmpz
from normal_form import form,key,nodes,edges,copies
def dot(a,b): return sum(x*y for x,y in zip(a,b) if x and y)
def prim(w):
    """w rational covector -> (primitive integer covector with positive first entry, factor >0) with |w| = factor*|primitive|"""
    den=1
    for x in w: den=den*Fr(x).denominator//math.gcd(den,Fr(x).denominator)
    z=[int(Fr(x)*den) for x in w]; g=0
    for x in z: g=math.gcd(g,x)
    if g==0: return None,0
    z=[x//g for x in z]
    if next(x for x in z if x)<0: z=[-x for x in z]
    return tuple(z),Fr(g,den)
def add(H,w,c,root=0):
    p,f=prim(w)
    if p is None: return
    h=H.setdefault(p,[0,0]); h[0]+=c*f; h[1]|=root
def clean(D,H):
    out={}
    for w,(c,r) in H.items():
        if c or r:
            c=Fr(c)
            if c.denominator!=1: return None
            out[w]=(int(c),r)
    return D,out
def metric(D,H):
    lab={}
    Q=[[0]*D for _ in range(D)]
    for w,l in H.items():
        t=(hash((l[0],l[1],17))%997)+1
        for i in range(D):
            if w[i]:
                for j in range(D):
                    if w[j]: Q[i][j]+=t*w[i]*w[j]
    return fmpq_mat(D,D,[fmpq(x) for r in Q for x in r])
def coroots(D,H):
    """{root: coroot v as rational vector with root(v)=2}"""
    Q=metric(D,H).inv(); Qi=[[Fr(int(Q[i,j].p),int(Q[i,j].q)) for j in range(D)] for i in range(D)]; R={}
    for w,l in H.items():
        if l[1]:
            x=[sum(Qi[i][j]*w[j] for j in range(D) if w[j]) for i in range(D)]; s=dot(w,x); R[w]=[2*y/s for y in x]
    return R
def invariant(D,H):
    """are the forms permuted by all reflections?"""
    try: R=coroots(D,H)
    except ZeroDivisionError: return False
    for a,v in R.items():
        for h,l in H.items():
            k=dot(h,v)
            if k==0: continue
            g=[x-k*y for x,y in zip(h,a)]; p,f=prim(g)
            if f!=1 or H.get(p)!=l: return False
    return True
def complete(v):
    """unimodular basis of Z^D starting with the primitive vector v: list of rows"""
    D=len(v); M=[list(map(int,v))]; U=[[int(i==j) for j in range(D)] for i in range(D)]   # column operations: v U = (1,0,..)
    w=list(map(int,v))
    for j in range(1,D):
        # make w[j]=0 with gcd in w[0]
        a,b=w[0],w[j]
        if b==0: continue
        g,x,y=ext(a,b)
        # new col0 = x*c0 + y*cj ; colj = -b/g*c0 + a/g*cj
        for r in U:
            c0,cj=r[0],r[j]; r[0]=x*c0+y*cj; r[j]=-(b//g)*c0+(a//g)*cj
        w[0]=g; w[j]=0
    if w[0]<0:
        for r in U: r[0]=-r[0]
        w[0]=-w[0]
    assert w[0]==1,'not primitive'
    Ui=fmpz_mat(U).inv()                                       # rows of U^{-1}: basis with v as first row
    B=[[int(fmpq(Ui[i,j]).p) for j in range(D)] for i in range(D)]
    assert B[0]==list(map(int,v)),(B[0],v)
    return B
def ext(a,b):
    if b==0: return (abs(a),1 if a>=0 else -1,0)
    g,x,y=ext(b,a%b); return g,y,x-(a//b)*y
def latt(v):
    p,f=prim(v); q=[Fr(x) for x in v]; i=next(i for i,x in enumerate(q) if x)
    return tuple(p) if q[i]>0 else tuple(-x for x in p)
def su2(D,H):
    """isolated SU(2) factors: (root, primitive lattice vector v along the coroot, charged matter)"""
    R=coroots(D,H)
    for a,v in R.items():
        if any(dot(b,v) for b in R if b!=a): continue
        z=latt(v); av=dot(a,z); M=[Fr(x,av) for x in a]          # M(v)=1, odd under the reflection
        T=Fr(H[a][0])*abs(av)                                    # coefficient of |M|
        ch=[(h,dot(h,z),l[0]) for h,l in H.items() if h!=a and dot(h,z)]
        yield a,z,M,T,ch
def newtheory(D,H,z,shift,drop,new,roots):
    """replaces the direction z: forms on the quotient are kept, `new` = list of (e-coefficient, form on the quotient, coefficient, root flag); the new coordinate e lies in shift(p)+Z"""
    B=complete(z); W=B[1:]; N={}
    for h,l in H.items():
        if h in drop: continue
        assert dot(h,z)==0
        x=(0,)+tuple(dot(h,w) for w in W); g=N.setdefault(prim(x)[0],[0,0]); g[0]+=l[0]; g[1]|=l[1]
    for k,f,c,r in new:
        x=[Fr(k)]+[dot(f,w)+k*dot(shift,w) for w in W]
        if r is None or not r: add(N,x,c)
        else: add(N,x,c,1)
    return clean(D,N)
def moves(D,H):
    """all theories one move away: (name, theory)"""
    out=[]; h=Fr(1,2); zero=[Fr(0)]*D
    def lin(*cs): return [sum(c*x[i] for c,x in cs) for i in range(D)]
    def pairs(L):
        """every n occurs with both signs: keep one of them"""
        res=[];seen={}
        for n,c in L:
            t=tuple(n); m=tuple(-x for x in n)
            if seen.get(m,0)>=c and m in seen: seen[m]-=c; continue
            seen[t]=seen.get(t,0)+c; res+=[list(t)]*c
        return res
    for a,z,M,T,ch in su2(D,H):
        drop={a}|{x for x,_,_ in ch}; box=T+4
        if box<0 or box%2: continue
        nz=int(box/2); fl={1:[],2:[],3:[]}; bad=False
        for x,k,c in ch:
            if c<0 or abs(k)>3: bad=True;break
            e=1 if k>0 else -1; fl[abs(k)].append(([e*Fr(p)-abs(k)*y for p,y in zip(x,M)],c))      # |k| M + n
        if bad: continue
        if nz and any(x.denominator!=1 for x in M): continue
        fl={k:pairs(L) for k,L in fl.items()}; fl[1]+=[zero]*nz; typ=(len(fl[1]),len(fl[2]),len(fl[3]))
        vec=[(1,zero,-4,1)]; root=(1,zero,-4,1)
        def sp(one,two=(),three=()):                                                                # matter of an Sp(1) node with flux e
            N=[(1,[s*x for x in l],1,0) for l in one for s in (1,-1)]+[(2,[s*x for x in l],1,0) for l in two for s in (1,-1)]+[(3,[s*x for x in l],1,0) for l in three for s in (1,-1)]
            return N+[root]
        if typ==(3,0,0):
            n1,n2,n3=fl[1]; lam=[lin((h,n1),(h,n2),(h,n3)),lin((h,n1),(-h,n2),(-h,n3)),lin((-h,n1),(h,n2),(-h,n3)),lin((-h,n1),(-h,n2),(h,n3))]
            out.append(('1',newtheory(D,H,z,lam[0],drop,[(1,[-x for x in l],1,0) for l in lam],0)))
        if typ==(1,1,0):
            n,=fl[1]; b,=fl[2]; l1=lin((h,b)); l2=lin((-h,b))
            for s in (1,-1): out.append(('1b',newtheory(D,H,z,l1,drop,[(1,[-x for x in l1],1,0),(1,[-x for x in l2],1,0),(2,[2*s*x for x in n],1,0)],0)))
        if typ==(0,0,1):
            v,=fl[3]                                                                                  # lambda1=0, mu=-2v
            out.append(('1c',newtheory(D,H,z,zero,drop,[(1,zero,1,0),(3,[2*x for x in v],1,0)],0)))
        if typ==(4,0,0):
            for s in (1,-1):
                n1,n2,n3,n4=fl[1][0],fl[1][1],fl[1][2],[s*x for x in fl[1][3]]
                N=[lin((h,n1),(h,n2),(h,n3),(h,n4)),lin((h,n1),(h,n2),(-h,n3),(-h,n4)),lin((h,n1),(-h,n2),(h,n3),(-h,n4)),lin((h,n1),(-h,n2),(-h,n3),(h,n4))]
                out.append(('2',newtheory(D,H,z,N[0],drop,sp(N),0)))
        if typ==(2,1,0):
            A,=fl[2]; n=fl[1]; d=lin((1,n[0]),(1,n[1])); e=lin((1,n[0]),(-1,n[1]))
            for x,y,w in ((d,A,e),(e,A,d)):                                                          # new: charge 2 unit x, doublets (y+w)/2, (y-w)/2
                N=[lin((h,y),(h,w)),lin((h,y),(-h,w))]; out.append(('2b',newtheory(D,H,z,N[0],drop,sp(N,[x]),0)))
        if typ==(1,0,1):
            A,=fl[3]; n,=fl[1]
            for s in (1,-1): N=lin((h,A),(s*h,n)); out.append(('2c',newtheory(D,H,z,N,drop,sp([N],(),[lin((h,A),(-3*s*h,n))]),0)))
    # U(1) with charges (1,1,1,1), (1,1,2), (1,3)
    roots=[w for w,l in H.items() if l[1]]; mat=[(w,l[0]) for w,l in H.items() if not l[1]]
    if roots: K=fmpz_mat([list(r) for r in roots]).nullspace(); Kb=[[int(K[0][i,j]) for i in range(D)] for j in range(K[1])]
    else: Kb=[[int(i==j) for j in range(D)] for i in range(D)]
    zdim=len(Kb)
    if zdim:
        res=[([dot(w,k) for k in Kb],w,c) for w,c in mat]; res=[x for x in res if any(x[0])]
        bas=[];rk=0                                                                                   # independent set of restricted forms
        for x in sorted(res,key=lambda x:-x[2]):
            t=fmpz_mat([y[0] for y in bas]+[x[0]])
            if t.rank()>rk: bas.append(x); rk+=1
            if rk==zdim: break
        if rk==zdim:
            A=fmpq_mat(fmpz_mat([x[0] for x in bas])).inv(); Ai=[[Fr(int(A[i,j].p),int(A[i,j].q)) for j in range(zdim)] for i in range(zdim)]; seen=set()
            for r in range(1,min(4,zdim)+1):
                for I in itertools.combinations(range(zdim),r):
                    if sum(bas[i][2] for i in I)>4: continue
                    for sg in itertools.product((1,2,3,-1,-2,-3),repeat=r):
                        if sg[0]<0 or sum(abs(x)*bas[i][2] for x,i in zip(sg,I))>4: continue
                        val=dict(zip(I,sg)); co=[sum(Ai[i][j]*val[j] for j in I) for i in range(zdim)]
                        v=[sum(co[i]*Kb[i][k] for i in range(zdim)) for k in range(D)]
                        if any(x.denominator!=1 for x in v): continue
                        v=tuple(int(x) for x in v); g=0
                        for x in v: g=math.gcd(g,x)
                        if g!=1 or v in seen: continue
                        seen.add(v); ch=[(w,dot(w,v),c) for w,c in mat]; ch=[x for x in ch if x[1]]
                        if any(c<0 for _,_,c in ch): continue
                        typ=sorted(abs(k) for _,k,c in ch for _ in range(c)); drop={w for w,_,_ in ch}
                        if sum(typ)!=4: continue
                        L={q:[[Fr(x) if k>0 else -Fr(x) for x in w] for w,k,c in ch if abs(k)==q for _ in range(c)] for q in (1,2,3)}   # q e - lambda
                        if typ==[1,1,1,1]:
                            lam=[lin((1,L[1][0]),(-1,l)) for l in L[1]]
                            N=[lin((h,lam[0]),(h,lam[1]),(-h,lam[2]),(-h,lam[3])),lin((h,lam[0]),(-h,lam[1]),(h,lam[2]),(-h,lam[3])),lin((h,lam[0]),(-h,lam[1]),(-h,lam[2]),(h,lam[3]))]
                            out.append(('1-',newtheory(D,H,v,N[0],drop,[(1,[s*x for x in l],1,0) for l in N for s in (1,-1)]+[(1,zero,-4,1)],0)))
                        if typ==[1,1,2]:
                            x,y=L[1]; w,=L[2]; a=lin((1,x),(-1,y)); n=lin((h,w),(-h,x),(-h,y))          # lambda1=-x.. : a=l1-l2, 2n=mu-l1-l2
                            out.append(('1b-',newtheory(D,H,v,n,drop,[(1,[s*t for t in n],1,0) for s in (1,-1)]+[(2,[s*t for t in a],1,0) for s in (1,-1)]+[(1,zero,-4,1)],0)))
                        if typ==[1,3]:
                            x,=L[1]; w,=L[3]; n=lin((h,w),(-3*h,x))
                            out.append(('1c-',newtheory(D,H,v,n,drop,[(3,[s*t for t in n],1,0) for s in (1,-1)]+[(1,zero,-4,1)],0)))
    return [(a,t) for a,t in out if t is not None]
