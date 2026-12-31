"""The chain of SO(N) and Sp(k) nodes of every nilpotent orbit closure of sp(n).

Read from left to right the nodes belong to the upper left blocks sp(1) < sp(2) < ... < sp(n):
    Sp(k_1) - SO(N_1) - Sp(k_2) - SO(N_2) - ... - SO(N_(n-1)) - Sp(k_n) ,   ordinary edges, a box f means f half-hypermultiplets.
Every SO(N) node has 2N half-hypers and every Sp(k) node has 4k.  An Sp(k) node is taken at one of the two most singular points of its Coulomb branch (node.cpp).

special orbit l:      rho = dual partition of 2n+1 (B-collapse of (l_1+1,l_2,...), transposed);  n_i = sum_m min(rho_m,i) - i ;  from right to left the nodes are Sp(n_1/2), SO(n_2), Sp(n_3/2), ...,
                      and node i has as many half-hypers in its box as rho has parts equal to i (one more on the last node)
reflections:          neighbouring SO(2r) nodes form a group if the Sp node between them has no box.  A group has a common reflection if the Sp nodes at both of its ends have a box or an SO(odd) neighbour.
                      This reflection is gauged.
other orbits l:       the chain of the special orbit of the same special piece; the reflection is not gauged but fixed for the groups in which the sp(j) block of a generic matrix of the orbit
                      has one pair of nonzero eigenvalues less than N_j/2:  SO(2r) becomes Sp(r-1) with an extra flux 0 or 1 (check_chains.py)

usage: python3 rule.py [n]     writes chains.txt and chains.json for n = 2..7, or prints one n"""
import sys,os,json,random
HERE=os.path.dirname(os.path.abspath(__file__)); P=2147483629
# ---------------------------------------------------------------- partitions
def parts(n,m=None):
    m=n if m is None else m
    if n==0: yield (); return
    for a in range(min(n,m),0,-1):
        for r in parts(n-a,a): yield (a,)+r
def tr(l): return tuple(sum(1 for x in l if x>i) for i in range(l[0])) if l else ()
def isC(l): return all(l.count(a)%2==0 for a in set(l) if a%2)
def isB(l): return all(l.count(a)%2==0 for a in set(l) if a%2==0)
def half_dim(l): n=sum(l)//2; return (n*(2*n+1)-(sum(a*a for a in tr(l))+sum(a%2 for a in l))//2)//2
def special(l): return isC(tr(l))
def orbits(n): return sorted([l for l in parts(2*n) if isC(l) and l[0]>1],key=lambda l:(half_dim(l),l))
def collapse_B(l):
    l=list(l)
    while not isB(tuple(x for x in l if x)):
        a=max(x for x in set(l) if x and x%2==0 and l.count(x)%2); i=max(j for j,x in enumerate(l) if x==a); l[i]-=1
        j=next((j for j in range(i+1,len(l)) if l[j]<a-1),None)
        if j is None: l.append(1)
        else: l[j]+=1
        l.sort(reverse=True)
    return tuple(x for x in l if x)
def dual(l): return tr(collapse_B((l[0]+1,)+tuple(l[1:])))
def special_of(l):
    c=[m for m in parts(sum(l)) if isC(m) and special(m) and dual(m)==dual(l)]; assert len(c)==1; return c[0]
# ---------------------------------------------------------------- ranks of the blocks of a random matrix of the orbit, over the field with P elements
def mm(A,B): Bt=list(zip(*B)); return [[sum(a*b for a,b in zip(r,c))%P for c in Bt] for r in A]
def rank(M):
    M=[list(r) for r in M]; r=0
    for c in range(len(M[0]) if M else 0):
        p=next((i for i in range(r,len(M)) if M[i][c]),None)
        if p is None: continue
        M[r],M[p]=M[p],M[r]; q=pow(M[r][c],P-2,P); M[r]=[x*q%P for x in M[r]]
        for i in range(r+1,len(M)):
            if M[i][c]: f=M[i][c]; M[i]=[(x-f*y)%P for x,y in zip(M[i],M[r])]
        r+=1
        if r==len(M): break
    return r
def matrix(l,seed=1):
    """random element of the orbit in the basis e_1,f_1,e_2,f_2,... with omega(e_i,f_i)=1"""
    n=sum(l)//2; N=2*n; X=[[0]*N for _ in range(N)]; pos=0; rng=random.Random(seed)
    for a in [a for a in l if a%2==0]:
        k=a//2; I=range(pos,pos+k); pos+=k
        for i in range(k-1): X[2*I[i+1]][2*I[i]]=1; X[2*I[i]+1][2*I[i+1]+1]=P-1
        X[2*I[-1]+1][2*I[-1]]=1
    for a in sorted([a for a in l if a%2],reverse=True)[::2]:
        I=range(pos,pos+a); pos+=a
        for i in range(a-1): X[2*I[i+1]][2*I[i]]=1; X[2*I[i]+1][2*I[i+1]+1]=P-1
    for _ in range(4*n+4):                               # conjugate with random transvections 1 + c v w(.,v) ; the inverse has -c
        v=[rng.randrange(P) for _ in range(N)]; c=rng.randrange(1,P); w=[0]*N
        for i in range(n): w[2*i]=v[2*i+1]; w[2*i+1]=(-v[2*i])%P
        T=lambda s: [[(int(i==j)+s*v[i]*w[j])%P for j in range(N)] for i in range(N)]
        X=mm(mm(T(c),X),T(P-c))
    return X
def block_data(l,seed=1):
    """r_j: pairs of nonzero eigenvalues of the sp(j) block; k_j: half the dimension of the space that is left at step j (reduced space), from the dimensions of the Sp(j) orbits of the blocks"""
    X=matrix(l,seed); n=sum(l)//2; r=[]; d=[0]; k=[]
    for j in range(1,n+1):
        B=[row[:2*j] for row in X[:2*j]]; Y=B
        for _ in range(4): Y=mm(Y,Y)
        r.append(rank(Y)//2); N=2*j; rows=[]
        for a in range(N):
            for b in range(a,N):
                A=[[0]*N for _ in range(N)]
                for u,v in {(a,b),(b,a)}: A[u^1][v]=1 if u%2 else P-1                        # J S , S symmetric
                C=mm(A,B); E=mm(B,A); rows.append([(x-y)%P for s,t in zip(C,E) for x,y in zip(s,t)])
        d.append(rank(rows)//2); k.append(d[j]-d[j-1]-(r[j-2] if j>1 else 0))
    return r[:n-1],k
# ---------------------------------------------------------------- the chain
def chain(l):
    """nodes from left to right: [('Sp',k,box) or ('SO',N,box)], and the groups of SO(2r) nodes with a common reflection: [(positions j of SO(N_j), 'gauged' or 'fixed')]"""
    n=sum(l)//2; ls=l if special(l) else special_of(l); rho=dual(ls)
    num=[sum(min(a,i) for a in rho)-i for i in range(1,2*n)]; box=[rho.count(i) for i in range(1,2*n)]; box[-1]+=1
    nodes=[('Sp',num[i]//2,box[i]) if i%2==0 else ('SO',num[i],box[i]) for i in range(2*n-2,-1,-1)]
    seen=lambda i: (nodes[i-1][1] if i else 0)+(nodes[i+1][1] if i+1<len(nodes) else 0)
    for i,(t,a,f) in enumerate(nodes): assert (2*seen(i)+f==2*a) if t=='SO' else (seen(i)+f==4*a),(l,nodes,i)
    odd=lambda i: nodes[i][2]>0 or any(0<=j<len(nodes) and nodes[j][1]%2 for j in (i-1,i+1))          # an Sp node that can compensate a reflection
    G=[]; cur=None
    for i in range(1,len(nodes),2):
        if nodes[i][1]%2: cur=None; continue
        if cur is None: cur=[i]; left=odd(i-1)
        else: cur.append(i)
        if odd(i+1) or nodes[min(i+2,len(nodes)-1)][1]%2 and i+2<len(nodes):
            if left and odd(i+1): G.append(tuple((x+1)//2 for x in cur))
            cur=None
    if ls==l: return nodes,[(g,'gauged') for g in G]
    r,_=block_data(l); fix=[g for g in G if all(r[j-1]==nodes[2*j-1][1]//2-1 for j in g)]
    assert half_dim(ls)-sum(map(len,fix))==half_dim(l) and fix; return nodes,[(g,'fixed' if g in fix else 'gauged') for g in G]
def text(nodes,refl):
    st={j:t for g,t in refl for j in g}; o=[]
    for i,(t,a,f) in enumerate(nodes): o.append('%s(%d)%s%s'%(t,a,'' if t=='Sp' else {'gauged':'^+','fixed':'^-'}.get(st.get((i+1)//2),''),'[%d]'%f if f else ''))
    return ' - '.join(o)
if __name__=='__main__':
    ns=[int(sys.argv[1])] if len(sys.argv)>1 else range(2,8); J=[]; T=[]
    for n in ns:
        T.append('sp(%d): %d nonzero orbits'%(n,len(orbits(n))))
        for l in orbits(n):
            nodes,refl=chain(l); J.append(dict(n=n,partition=l,D=half_dim(l),special=special(l),nodes=nodes,reflections=refl)); T.append('  %-26s D = %-3d %s'%(l,half_dim(l),text(nodes,refl)))
            if special(l): assert sum(a//2 if t=='SO' else a for t,a,f in nodes)==half_dim(l)
    if len(sys.argv)>1: print('\n'.join(T)); sys.exit()
    head=__doc__.split('usage')[0]+'\nIn the list: [f] is a box, ^+ means that the common reflection of the group of this SO(2r) node is gauged, ^- that it is fixed.\n\n'
    open(os.path.join(HERE,'chains.txt'),'w').write(head+'\n'.join(T)+'\n'); json.dump(J,open(os.path.join(HERE,'chains.json'),'w'),indent=0); print('written: %d orbits'%len(J))
