"""Hilbert series of the branch on which the D3 branes move along the NS5 branes ("Coulomb branch" in section 2b of
coulomb/new_quivers_summary), for a linear N=4 Chern-Simons-matter quiver with SO and Sp nodes.

A quiver is a list of blocks:
   ('SO',N)              SO(N) at level 0, N even
   ('Sp',r)              Sp(r) at level 0
   ('SpSO',r,N,k)        Sp(r) at level k  ~  SO(N) at level -2k     (the left neighbour couples to Sp(r), the right one to SO(N))
   ('SOSp',N,r,k)        SO(N) at level 2k ~  Sp(r) at level -k      (the left neighbour couples to SO(N), the right one to Sp(r))
"-" is a half-hyper in the bifundamental, "~" a twisted half-hyper in the bifundamental.
Every flux is an integer.  t^2 counts Delta = 1.  Contributions to the exponent of t (= 2 R_C):
   level 0 node      -2 sum_{roots>0} |alpha(m)|
   node with level   -1 sum_{roots>0} |alpha(m)|                      (no adjoint chiral, so half of the usual amount)
   edge  -           1/2 sum_{w,w'} |w(m)+w'(n)|
   edge  ~           0, but the Gauss law forces equal fluxes on its two ends and costs 2k sum_i |m_i| for the dressing
"""
import itertools, sys
from collections import Counter
def pairs(m): return sum(abs(m[i]-m[j])+abs(m[i]+m[j]) for i in range(len(m)) for j in range(i+1,len(m)))
def roots(typ,m): return pairs(m)+(2*sum(map(abs,m)) if typ=='Sp' else 0)
def casimirs(typ,m):
    d=[]
    for v,q in Counter(abs(x) for x in m).items():
        if v: d+=range(1,q+1)
        elif typ=='Sp': d+=[2*j for j in range(1,q+1)]
        else: d+=[2*j for j in range(1,q)]+[q]
    return d
def fluxes(typ,r,B):
    for m in itertools.combinations_with_replacement(range(B,-1,-1),r):
        yield m
        if typ=='SO' and r and m[-1]>0: yield m[:-1]+(-m[-1],)
def block(b,B):
    """list of (flux seen from the left, flux seen from the right, exponent, casimir degrees)"""
    out=[]
    if b[0] in('SO','Sp'):
        r=b[1]//2 if b[0]=='SO' else b[1]
        for m in fluxes(b[0],r,B): out.append((m,m,-2*roots(b[0],m),casimirs(b[0],m)))
        return out
    if b[0]=='SpSO': r,N,k=b[1:]
    else: N,r,k=b[1:]
    pad=N//2-r                                                        # unmatched Cartan components carry no flux
    typ='SO' if pad<=0 else 'Sp'                                      # what is left of the Weyl group and the Casimirs
    for n in fluxes(typ,min(r,N//2),B):
        so=n+(0,)*max(pad,0); sp=n+(0,)*max(-pad,0)
        e=-roots('Sp',sp)-roots('SO',so)+2*k*sum(map(abs,n)); out.append((sp,so,e,casimirs(typ,n)) if b[0]=='SpSO' else (so,sp,e,casimirs(typ,n)))
    return out
def edge(m,n): return sum(abs(x-y)+abs(x+y) for x in m for y in n)
def ser(d,K):
    r=[1]+[0]*K
    for e in d:
        for i in range(e,K+1): r[i]+=r[i-e]
    return r
def hilbert(quiver,K,B=None,graded=False):
    """coefficients of t^0,t^2,...,t^(2K);  graded=True: dictionary {flux of the first SO(2): coefficients}"""
    B=B or K
    cur=None
    for b in quiver:
        pts=[(l,r,e,ser(c,K)) for l,r,e,c in block(b,B)]
        new=[]
        for l,r,e,c in pts:
            acc={}
            if cur is None: acc[(l[0] if graded else 0,e)]=1; tot={(l[0] if graded else 0):{e:[1]+[0]*K}}
            else:
                tot={}
                for r0,F in cur:
                    w=edge(r0,l)
                    for g,D in F.items():
                        for e0,p in D.items():
                            x=e0+w+e; T=tot.setdefault(g,{}); q=T.get(x)
                            if q is None: T[x]=list(p)
                            else:
                                for i,v in enumerate(p): q[i]+=v
            res={}
            for g,D in tot.items():
                E={}
                for x,p in D.items():
                    q=[0]*(K+1)
                    for i,v in enumerate(p):
                        if v:
                            for j in range(K+1-i): q[i+j]+=v*c[j]
                    E[x]=q
                res[g]=E
            new.append((r,res))
        # merge exponents: keep only what can still contribute (relative to the minimum the cutoff is generous)
        cur=[]
        for r,res in new:
            z={}
            for g,D in res.items():
                lo=min(D); q=[0]*(K+1)
                for x,p in D.items():
                    assert (x-lo)%2==0; s=(x-lo)//2
                    for i in range(K+1-s): q[i+s]+=p[i]
                z[g]={lo:q}
            cur.append((r,z))
    H={}
    for r,z in cur:
        for g,D in z.items():
            for x,p in D.items():
                assert x>=0 and x%2==0,(r,x); h=H.setdefault(g,[0]*(K+1))
                for i in range(K+1-x//2): h[i+x//2]+=p[i]
    return H if graded else H[0]
def tail(n):
    """SO(2)-Sp(1)-SO(4)-Sp(2)-... with n nodes"""
    return [('SO',j+1) if j%2 else ('Sp',j//2) for j in range(1,n+1)]
def text(q):
    s=[]
    for b in q:
        if b[0]=='SO': s.append('SO(%d)'%b[1])
        elif b[0]=='Sp': s.append('Sp(%d)'%b[1])
        elif b[0]=='SpSO': s.append('Sp(%d)_%d ~ SO(%d)_%d'%(b[1],b[3],b[2],-2*b[3]))
        else: s.append('SO(%d)_%d ~ Sp(%d)_%d'%(b[1],2*b[3],b[2],-b[3]))
    return ' - '.join(s)
