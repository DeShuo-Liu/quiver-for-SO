"""The quiver of the so(8) note with fluxes in Z+1/3 and Z+2/3:   (2^2,1^4):  U(3) =3> U(2)[1]   (a triple edge, U(3) is the long node).
It is the twisted affine diagram U(3) =3> U(2) - U(1) of arXiv:2002.05716, Table 6, with the overall U(1) removed at the short U(1) node.  The weights of the
triple edge are 3m-q, so the fluxes of U(3) may lie in Z, Z+1/3 or Z+2/3.

1. The copies that the edges and the box allow, each to all orders in t (../fine_fluxes/copies.py).  All three together give the orbit.  The integer copy alone is
   a Z3 quotient: its series is the third row of Table 6 of arXiv:2002.05716.
2. The same with the overall U(1) removed at the U(2) node instead: U(3) =3> Sp(1) - SO(2), six copies.
3. Second program: whole lattice and whole Weyl group summed directly, with the topological charges.  The charges at t^2 must be the roots of so(8), and the
   series with charges must be the character of the orbit closure (orbit side from ../so7_all_orbits/so7_refined.py).
4. Quiver B of (3,2^2,1), copy by copy to all orders, if asked for: python3 so8_fine.py 5 B   (some minutes)

usage: python3 so8_fine.py 5      part 3 goes through t^10"""
import sys,os,itertools,random
from fractions import Fraction as F
from collections import Counter
from math import comb
import numpy as np
H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H,os.path.join(H,'..','fine_fluxes'),os.path.join(H,'..','so7_all_orbits')]
from copies import Copy,allowed,MU,SHORT
from so8_all import show,orbit,numerator
from so8_B_lattice import minimal_f4
from signed_perm import signed_perms,det_poly,inv_series
from so7_refined import embeddings,orbit_weights,simple_roots,P
LAM=(2,2,1,1,1,1)                                                    # rows as in so8_all.py; all allowed copies are summed
FINE=(LAM,'triple edge',[('u',3,0),('u',2,1)],[(0,1,'>>')],{}); OTHER=(LAM,'the same, U(1) removed at U(2)',[('u',3,0),('c',1,0),('d',1,0)],[(0,1,'>>'),(1,2,'-')],{})
def all_orders(q,e,copies,D,num):
    """series of every copy through the degree of a common denominator of all of them, and whether the sum is num(x)/(1-x)^(2D), x = t^2"""
    C=[Copy(q,e,x) for x in copies]; M=sum(c.bound() for c in C)+2*D; h=[c.series(M) for c in C]; n=numerator([sum(z) for z in zip(*h)],D,M)
    return M,h,n[:len(num)]==num and not any(n[len(num):])
def copy_(x): return '('+', '.join(map(str,x))+')'
# ---------- second program
def direct(q,e,x,K,fug={},mod=0):
    """sum over the whole coset x + Z^n and the whole Weyl group, 1/|W| sum_w sum_{w m = m} t^(2 Delta) z^J / det(1 - t^2 w), coefficients of t^0, ..., t^(2K).
    J is the sum of the fluxes of a node; fug[i] maps J of node i to a number"""
    L=int(np.lcm.reduce([z.denominator for z in x])); nb={i:[] for i in range(len(q))}; norm=1
    for i,j,k in e: a,b=MU[k]; nb[i].append((j,a,b)); nb[j].append((i,b,a))
    s={0:F(1)}
    while len(s)<len(q):
        for i in list(s):
            for j,a,b in nb[i]: s[j]=s[i]*b/a                                                                                  # a m_i follows b m_j
    B=[int(K*max(s.values())/s[i])+2 for i in range(len(q))]                                                                   # so short nodes need larger fluxes
    def rec(i,p):
        nonlocal norm
        T,r,f=q[i]; U=T=='u'; v=[int(L*x[i])+L*n for n in range(-B[i]-1,B[i]+2)]; M=np.array(list(itertools.product([y for y in v if abs(y)<=L*B[i]],repeat=r)),dtype=np.int64)
        E=(f-SHORT[T])*abs(M).sum(1); C=np.zeros((len(M),K+1),dtype=object); W=0
        for a in range(r):
            for b in range(a+1,r): E=E-2*abs(M[:,a]-M[:,b])-(0 if U else 2*abs(M[:,a]+M[:,b]))
        for p_,s in signed_perms(r):
            neg=sum(y<0 for y in s)
            if (U and neg) or (T=='d' and neg%2): continue
            W+=1; fix=np.all(M[:,list(p_)]==np.array(s)*M,axis=1); C[fix]+=np.array(inv_series(det_poly(p_,s),K),dtype=object)
        norm*=W
        if i in fug: C=C*np.array([fug[i](F(int(y),L)) for y in M.sum(1)],dtype=object)[:,None]
        key,iv=np.unique(np.sort(M if U else abs(M),axis=1),axis=0,return_inverse=True); iv=np.asarray(iv).reshape(-1)              # one row for each Weyl orbit
        c=np.zeros((len(key),K+1),dtype=object); np.add.at(c,iv,C); low=np.zeros(len(key),dtype=np.int64); low[iv]=E; M,E,C=key,low,(c%mod if mod else c)
        for j,a,b in nb[i]:
            if j==p: continue
            Q,Eq,Cq=rec(j,i); uu=U and q[j][0]=='u'; X=np.tile(Eq,(len(M),1))
            for s in range(M.shape[1]):
                for t in range(Q.shape[1]): y,z=a*M[:,[s]],b*Q[:,t][None,:]; X=X+abs(y-z)+(0 if uu else abs(y+z))
            low=X.min(1); new=np.zeros((len(M),K+1),dtype=object)
            for d in range(2*K+1):
                ii,jj=np.nonzero(X==low[:,None]+L*d)
                if len(ii): assert d%2==0,'odd power of t'; S=np.zeros((len(M),K+1),dtype=object); np.add.at(S,ii,Cq[jj]); new[:,d//2:]+=S[:,:K+1-d//2]
            out=np.zeros_like(new)
            for d in range(K+1): out[:,d:]+=C[:,[d]]*new[:,:K+1-d]
            E,C=E+low,(out%mod if mod else out)
        return M,E,C
    M,E,C=rec(0,None); h=[0]*(K+1); assert not (E%(2*L)).any() and E.min()>=0
    for d,c in zip(E//(2*L),C):
        for k in range(K+1-min(int(d),K+1)): h[int(d)+k]+=c[k]
    return [y*pow(norm,mod-2,mod)%mod for y in h] if mod else [F(y)/norm for y in h]
def symmetry(lam,q,e,copies,K):
    """charges of the operators at t^2, a map of the simple roots to charges that reproduces them, and whether the series with charges is the character through t^(2K)"""
    ch=[i for i,(T,r,f) in enumerate(q) if T=='u' or (T,r)==('d',1)]; u=max(z.denominator for x in copies for i,z in enumerate(x) for z in [z*q[i][1]]); R=61; bits=16
    big=lambda k: lambda J: F(2)**int(bits*u*J*R**k)                                                                            # read all charges from one large number
    v=sum(direct(q,e,x,1,{i:big(k) for k,i in enumerate(ch)})[1] for x in copies)*F(2)**(bits*R**len(ch)); assert v.denominator==1; v=int(v); cur=Counter(); c=0
    while v:
        m=v&(2**bits-1); v>>=bits
        if m:
            z=c-R**len(ch); J=[]
            for _ in ch: y=(z+R//2)%R-R//2; J.append(y); z=(z-y)//R
            assert z==0; cur[tuple(J)]+=m
        c+=1
    rng=random.Random(1); w=[rng.randrange(2,P-1) for _ in ch]; fug={i:(lambda J,z=z:pow(z,int(u*J)%(P-1),P)) for i,z in zip(ch,w)}; left=[sum(c)%P for c in zip(*[direct(q,e,x,K,fug,P) for x in copies])]
    r=sum(lam)//2; A=np.linalg.inv(np.array(simple_roots(sum(lam)),dtype=float).T); wt=[]
    for D in orbit_weights(lam,K): wt.append([([int(round(y)) for y in A@(np.array(k,dtype=float)/2)],m) for k,m in D.items()])       # weights in terms of the simple roots
    im0=None
    for im in embeddings(lam,cur):
        im0=im0 or im; val=[1]*r
        for i,y in enumerate(im):
            for z,n in zip(w,y): val[i]=val[i]*pow(z,n%(P-1),P)%P
        right=[]
        for D in wt:
            s=0
            for k,m in D:
                for z,n in zip(val,k): m=m*pow(z,n%(P-1),P)%P
                s+=m
            right.append(s%P)
        if right==left: return cur,im,True,u
    return cur,im0,False,u
if __name__=='__main__':
    K=int(sys.argv[1]); D,num=orbit(LAM)
    for lam,name,q,e,_ in (FINE,OTHER):
        A=allowed(q,e); M,h,ok=all_orders(q,e,A,D,num); print('%s   %d copies allowed (classes of the nodes in this order)'%(show(q,e),len(A)))
        for x,s in zip(A,h): print('   %-18s %s'%(copy_(x),s[:6]))
        print('   all copies         %s   %s (2^2,1^4) of so(8) to all orders, compared through t^%d'%([sum(z) for z in zip(*h)][:6],'EQUAL to' if ok else 'DIFFERS from',2*M))
        if q is FINE[2]:                                                                                                       # (1+x)(1+3t+6x+3t^3+x^2)(1-3t+6x-3t^3+x^2) with x = t^2
            z3=[1]
            for f in ((1,1),(1,3,20,3,1)): z3=[sum(z3[i]*f[k-i] for i in range(len(z3)) if 0<=k-i<len(f)) for k in range(len(z3)+len(f)-1)]
            n=numerator(h[0],D,M); print('   integer copy       %s the series of the Z3 quotient in arXiv:2002.05716, Table 6: (1+x)(1+3x+20x^2+3x^3+x^4)/(1-x)^10'%('EQUAL to' if n[:6]==z3 and not any(n[6:]) else 'DIFFERS from'))
        tot=[sum(c) for c in zip(*[direct(q,e,x,K) for x in A])]; ref=[sum(num[j]*comb(2*D-1+k-j,k-j) for j in range(min(k,D)+1)) for k in range(K+1)]
        print('   second program     %s   %s through t^%d'%([int(y) for y in tot],'agrees' if tot==ref else 'DIFFERS',2*K)); cur,im,ok,u=symmetry(lam,q,e,A,K)
        print('   charges at t^2%s %s: %s'%(' (x %d)'%u if u>1 else '    ',' '.join('%s:%d'%(str(k).replace(' ',''),m) for k,m in sorted(cur.items())),'the roots of so(8) (simple roots -> %s)'%im if im else 'NOT the roots of so(8)'))
        print('   series with charges %s the character of the orbit closure through t^%d'%('is' if ok else 'is NOT',2*K),flush=True)
    if 'B' in sys.argv[2:]:
        q,e=[('u',1,0),('u',2,0),('u',3,0),('c',1,0),('u',1,0)],[(0,1,'-'),(1,2,'-'),(2,3,'>'),(3,4,'<')]; A=allowed(q,e); C=[Copy(q,e,x) for x in A]; M=sum(c.bound() for c in C)+16
        print('%s   %d copies allowed'%(show(q,e),len(A))); h={}
        for x,c in zip(A,C): h[x]=c.series(M); print('   %-26s %s'%(copy_(x),h[x][:5]),flush=True)
        f4=numerator([minimal_f4(k) for k in range(12)],8,11)[:9]; Z=A[0]; s=(F(1,2),F(1,2),F(1,2),F(0),F(1,2))
        for S,n,t in (([Z,s],orbit((3,2,2,1))[1],'(3,2^2,1) of so(8)'),([x for x in A if not x[3]],orbit((2,2,2,2,1))[1],'(2^4,1) of so(9)'),(A,f4,'the minimal orbit of F4')):
            y=numerator([sum(z) for z in zip(*[h[x] for x in S])],8,M); print('   %d copies  %s %s to all orders, compared through t^%d'%(len(S),'EQUAL to' if y[:9]==n and not any(y[9:]) else 'DIFFERS from',t,2*M))
