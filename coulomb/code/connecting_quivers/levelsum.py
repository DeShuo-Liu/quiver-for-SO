"""Exact sums of monopole formulas with background fluxes, for ALL background fluxes at once and without a cutoff.

Both sides of a move are functions f(n;t) of t and of the background flux n.  The generating function  sum_n u1^.. u2^.. f(n;t)  is a rational function of t and the fugacities u.
It is evaluated at a random point of the field with P = 2^61-1 elements.  Method: 2 Delta is a sum over levels l > 0 of a function of the state of the quiver at this level
(for every node: how many fluxes are above l and below -l).  So the sum over the fluxes is a product of transfer steps, with a geometric series for every state.

total(nodes, edges, copies, ext, t, U)
  nodes   (type, rank, box, bg): type u U(r), d SO(2r), b SO(2r+1), c Sp(r), r the sector of O(2r+2) with one reflection (r fluxes), w the trace of the exchange of two equal nodes U(r) (the same r fluxes on both);
          bg = 1: background flux n1 >= n2 >= ... >= 0, no vector multiplet, no Casimir factor ('u' is joined to other U nodes by |x-n|, 'c' by |x+-n|);  bg = 2: background flux of U(r) with any signs
  edges   (i, j, symbol):  '-' |x-y|,  '=' 2|x-y|,  '>' |2x-y|,  '<' |x-2y|,  '>>' |3x-y|,  '0' no term (only fixes the relative scale);  with both signs +-y unless both nodes are U nodes
  copies  classes of the fluxes of the nodes mod 1, entries 0 or 1/2
  ext     function (state, scales) -> exponents of the fugacities U per unit of the level
  allow   optional condition on the states, for inequalities between background fluxes (it must hold at every level)
series_total: the same without U nodes, with an extra weight exp(eps * ...), as a power series in eps with ORDER[0] terms (for limits of Hall-Littlewood functions)."""
import itertools,random,math
from fractions import Fraction as Fr
P=(1<<61)-1; H=Fr(1,2); ORDER=[9]
def inv(a): return pow(a,P-2,P)
EDGE={'-':(1,1,1),'=':(1,1,2),'>':(2,1,1),'<':(1,2,1),'>>':(3,1,1),'0':(1,1,0)}
ROOT=[0]                                                                        # t = ROOT^12, so that fractional powers exist
def scales(nodes,edges):
    n=len(nodes); s=[None]*n; s[0]=Fr(1)
    for _ in range(n):
        for i,j,k in edges:
            p,q,_=EDGE[k]
            if s[i] is not None and s[j] is None: s[j]=s[i]*q/p
            if s[j] is not None and s[i] is None: s[i]=s[j]*p/q
    assert None not in s,'not connected'
    for i,j,k in edges: assert s[i]/s[j]==Fr(*EDGE[k][:2]),'scales'
    return s
def states(nodes): return [[(p,w-p) for w in range(r+1) for p in range(w+1)] if T in 'uw' and bg!=1 else [(q,0) for q in range(r+1)] for T,r,f,bg in nodes]
def energy(nodes,edges,s,z):
    """2 Delta per unit of the level s*m"""
    e=Fr(0)
    for (T,r,f,bg),(a,b),si in zip(nodes,z,s):
        q=a+b; v=f*q
        if not bg:
            if T in 'uw': v-=2*(a*(r-a)+b*(r-b))
            else:
                v-=4*(r*(r-1)//2-(r-q)*(r-q-1)//2)
                if T in 'cr': v-=4*q
                if T=='b': v-=2*q
        e+=Fr(v*(2 if T=='w' else 1))/si
    for i,j,k in edges:
        p,q,c=EDGE[k]; (Ti,ri,_,_),(Tj,rj,_,_)=nodes[i],nodes[j]; A,B=z[i],z[j]
        if Ti in 'uw' and Tj in 'uw': v=sum(A[x]*(rj-B[x])+(ri-A[x])*B[x] for x in (0,1))
        else:
            qa,qb=sum(A),sum(B); v=2*(ri*rj-(ri-qa)*(rj-qb))
            if Ti=='b': v+=qb
            if Tj=='b': v+=qa
        e+=Fr(c*v*p*(2 if 'w' in Ti+Tj else 1))/s[i]
    return e
def grid(s,cp):
    """spacing of the possible levels, and for every node the period and the offset of its levels on this grid"""
    n=len(s); L=[2*x for x in s]+[2*s[i]*Fr(c) for i,c in enumerate(cp)]; den=1; g=0
    for x in L: den=den*x.denominator//math.gcd(den,x.denominator)
    for x in L: g=math.gcd(g,int(x*den))
    unit=Fr(g,2*den); per=[int(x/unit) for x in s]; off=[int(s[i]*Fr(c)/unit) for i,c in enumerate(cp)]; Q=1
    for x in per: Q=Q*x//math.gcd(Q,x)
    return unit,per,off,Q
def casimirs(nodes,t):
    geo=[0]; fac=[1]; evn=[1]
    for d in range(1,max(x[1] for x in nodes)+1): geo.append(inv(1-pow(t,2*d,P))); fac.append(fac[-1]*geo[-1]%P); evn.append(evn[-1]*inv(1-pow(t,4*d,P))%P)
    return geo,fac,evn,[pow_even(d,t) for d in range(len(fac))]
def pow_even(d,t):
    f=1
    for k in range(1,d+1): f=f*inv(1-pow(t,4*k,P))%P                            # Casimir factor of U(d) with t^2 in place of t
    return f
def zero_factor(nodes,z,off,per,C,t):
    """Casimir factors of the zero fluxes (0 if zero is not in the lattice)"""
    geo,fac,evn,two=C; f=1
    for i,(T,r,_,bg) in enumerate(nodes):
        q=r-sum(z[i])
        if q and off[i]%per[i]: return 0
        if bg: continue
        if T=='u': f=f*fac[q]%P
        elif T=='w': f=f*two[q]%P
        elif T=='d': f=f*(2 if q==0 else evn[q-1]*geo[q])%P                     # q=0: the two signs of the last flux
        elif T=='r': f=f*evn[q]%P*inv(1+pow(t,2*q+2,P))%P
        else: f=f*evn[q]%P
    return f
def power(x,a): a=Fr(12*a); assert a.denominator==1,a; a=int(a); return pow(x,a,P) if a>=0 else inv(pow(x,-a,P))
def lower(nodes,C):
    """for every node: its states, the index of every state, and for every state the list (index, Casimir factor) of the smaller ones.  The factor belongs to the fluxes that sit between the two"""
    out=[]
    for (T,r,f,bg),L in zip(nodes,states(nodes)):
        L=sorted(L,key=sum); c1=C[3] if T=='w' else C[1]; out.append((L,[[(j,1 if bg else c1[a-c]*c1[b-d]%P) for j,(c,d) in enumerate(L[:i]) if c<=a and d<=b] for i,(a,b) in enumerate(L)]))
    return out
def total(nodes,edges,copies,ext,t,U,allow=lambda z:True):
    """The states z=(z_1,...,z_n) are visited from small to large.  W[l][z]: sum over all fluxes below the level l, if the state at the level l is z.  The transitions z -> y factor over the nodes, so they are done one
    node after the other: S_i(z) is the sum of W over all y with y_j <= z_j for j <= i and y_j = z_j for j > i, with the Casimir factors"""
    s=scales(nodes,edges); C=casimirs(nodes,t); LO=lower(nodes,C); n=len(nodes); tot=0; dim=[len(L) for L,_ in LO]; st=[1]*n
    for i in range(n-2,-1,-1): st[i]=st[i+1]*dim[i+1]
    size=st[0]*dim[0]; order=sorted(itertools.product(*map(range,dim)),key=lambda c: sum(sum(LO[i][0][x]) for i,x in enumerate(c)))
    for cp in copies:
        unit,per,off,Q=grid(s,cp); S=[[[0]*size for _ in range(n+1)] for _ in range(Q)]; hop=[[(l-off[i])%per[i]==0 for i in range(n)] for l in range(Q)]
        for c in order:
            z=tuple(LO[i][0][x] for i,x in enumerate(c)); k=sum(x*y for x,y in zip(c,st)); D=[]; R=[]
            for l in range(Q):
                d=[]
                for i in range(n):
                    v=0
                    if hop[l][i]:
                        Si=S[l][i]; b=k-c[i]*st[i]
                        for j,f in LO[i][1][c[i]]: v+=f*Si[b+j*st[i]]
                    d.append(v%P)
                D.append(d); R.append(sum(d)%P)
            if not any(map(sum,z)): W=[1]*Q
            elif not allow(z): W=[0]*Q
            else:
                x=power(ROOT[0],energy(nodes,edges,s,z)*unit)
                for a,y in zip(ext(z,s),U): x=x*power(y,a*unit)%P
                gi=inv(1-pow(x,Q,P)); W=[]
                for l in range(Q):
                    w=0; y=1
                    for j in range(Q): y=y*x%P; w+=y*R[(l+1+j)%Q]
                    W.append(w%P*gi%P)
            for l in range(Q):
                w=W[l]; S[l][0][k]=w
                for i in range(n): w=(w+D[l][i])%P; S[l][i+1][k]=w
            tot+=W[0]*zero_factor(nodes,z,off,per,C,t)
    return tot%P
def steps(nodes,C,z,l,per,off):
    """the same transitions, all at once (used by series_total)"""
    out=[]
    for i in range(len(nodes)):
        if (l-off[i])%per[i]: out.append([(z[i],1)])
        else: out.append([((a,b),1 if nodes[i][3] else C[1][z[i][0]-a]*C[1][z[i][1]-b]%P) for a in range(z[i][0]+1) for b in range(z[i][1]+1)])
    return itertools.product(*out)
# ---------- power series in eps
def smul(a,b): return [sum(a[i]*b[n-i] for i in range(n+1))%P for n in range(ORDER[0])]
def sadd(a,b): return [(x+y)%P for x,y in zip(a,b)]
def sinv(a):
    i0=inv(a[0]); r=[i0]
    for n in range(1,ORDER[0]): r.append(-i0*sum(a[i]*r[n-i] for i in range(1,n+1))%P)
    return r
def sexp(a):
    r=[1]
    for n in range(1,ORDER[0]): r.append(r[-1]*a%P*inv(n)%P)
    return r
def series_total(nodes,edges,copies,ext,t,U):
    """ext: (exponents of U, [(coefficient, a), ...]) for the weight exp(eps * sum coefficient*a)"""
    s=scales(nodes,edges); Z=sorted(itertools.product(*states(nodes)),key=lambda z:sum(map(sum,z))); C=casimirs(nodes,t); tot=[0]*ORDER[0]; one=[1]+[0]*(ORDER[0]-1)
    for cp in copies:
        unit,per,off,Q=grid(s,cp); W=[{} for _ in range(Q)]
        for z in Z:
            if not any(map(sum,z)):
                for l in range(Q): W[l][z]=one
                continue
            ex,ep=ext(z,s); x=power(ROOT[0],energy(nodes,edges,s,z)*unit)
            for a,y in zip(ex,U): x=x*power(y,a*unit)%P
            e=0
            for c,a in ep: c=Fr(c)*unit; e+=c.numerator*inv(c.denominator)*a
            X=[x*c%P for c in sexp(e%P)]; R=[]
            for l in range(Q):
                r=[0]*ORDER[0]
                for c in steps(nodes,C,z,l,per,off):
                    y=tuple(a[0] for a in c)
                    if y!=z:
                        f=1
                        for a in c: f=f*a[1]%P
                        r=[(u+f*v)%P for u,v in zip(r,W[l][y])]
                R.append(r)
            xp=[one]
            for _ in range(Q): xp.append(smul(xp[-1],X))
            gi=sinv([(int(i==0)-c)%P for i,c in enumerate(xp[Q])])
            for l in range(Q):
                w=[0]*ORDER[0]
                for j in range(Q): w=sadd(w,smul(xp[j+1],R[(l+1+j)%Q]))
                W[l][z]=smul(w,gi)
        for z in Z:
            f=zero_factor(nodes,z,off,per,C,t)
            if f: tot=[(u+f*v)%P for u,v in zip(tot,W[0][z])]
    return tot
def equal(f,points=2,seed=5):
    """f(t,U) -> (left,right), compared at random points"""
    rnd=random.Random(seed); ok=True
    for _ in range(points):
        ROOT[0]=rnd.randrange(2,P); a,b=f(pow(ROOT[0],12,P),[rnd.randrange(2,P) for _ in range(3)]); ok&=a==b
    return ok
