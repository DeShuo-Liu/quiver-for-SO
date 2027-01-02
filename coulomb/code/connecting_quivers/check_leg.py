"""One leg of the fork at zero flavour flux: U(k) with 2k flavours written as Sp(1)_p - SO(2) coupled to a piece R_k:   F(q) = sum_p R_k(p) V(p) T_p(q).
V(p): vector multiplet of Sp(1)_p with its factor P,  T_p(q): the tail Sp(1)_p - SO(2)_r with charge q^(2r).  Prints R_k(0) for k=1..4, t^(-4p) R_k(p) for p=1, and the series of C^2/E6, which must be R_3(0)."""
T=40
def ser(num,den):
    """product of (1-c t^a) in num / den as {q-power: [coefficients]}: a list of (a,b) means (1 - t^a q^b)"""
    S={0:[1]+[0]*T}
    for a,b in num:
        N={}
        for w,c in S.items():
            for s,(da,db) in ((1,(0,0)),(-1,(a,b))):
                d=N.setdefault(w+db,[0]*(T+1))
                for i in range(T+1-da): d[i+da]+=s*c[i]
        S=N
    for a,b in den:
        N={}; cur=S
        while any(any(c) for c in cur.values()):
            for w,c in cur.items():
                d=N.setdefault(w,[0]*(T+1))
                for i in range(T+1): d[i]+=c[i]
            nx={}
            for w,c in cur.items():
                d=[0]*a+c[:T+1-a]
                if any(d): nx[w+b]=d
            cur=nx
        S=N
    return S
def F(k):
    """Coulomb branch series of U(k) with 2k flavours"""
    return ser([(2*(2*k+1-j),0) for j in range(1,k+1)],[(2*j,0) for j in range(1,k+1)]+[(2*j,s*2) for j in range(1,k+1) for s in (1,-1)])
for k in (1,2,3,4):
    f=F(k); g=lambda w: f.get(w,[0]*(T+1)); G=[]
    for w in (0,2,4): d=[a-b for a,b in zip(g(w),g(w+2))]; G.append(d[w:]+[0]*w)                 # G_w = sum_{n<=w} R(n) V(n),  n=2p even
    RV0=G[0]; R0=[RV0[i]-(RV0[i-4] if i>=4 else 0) for i in range(T+1)]
    print('k=%d  R(0) ='%k,' + '.join('%d t^%d'%(c,i) for i,c in enumerate(R0) if c)[:300])
    d=[a-b for a,b in zip(G[1],G[0])]; R1=[d[i]-(d[i-2] if i>=2 else 0) for i in range(T+1)]; print('     t^(-4p) R(1) =',' + '.join('%d t^%d'%(c,i) for i,c in enumerate(R1) if c and i<T-4)[:200])
e=ser([(24,0)],[(6,0),(8,0),(12,0)])[0]; print('C^2/E6  :',' + '.join('%d t^%d'%(c,i) for i,c in enumerate(e) if c)[:300])
