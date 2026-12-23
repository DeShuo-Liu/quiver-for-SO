"""rho (partition of 8 for sp(4)) -> orbit of so(9): B-collapse of the transpose of (rho,1); and the chain T_rho[Sp(4)] it belongs to."""
def parts(n,m=None):
    m=m or n
    if n==0: yield (); return
    for k in range(min(n,m),0,-1):
        for r in parts(n-k,k): yield (k,)+r
tr=lambda p:tuple(sum(1 for x in p if x>i) for i in range(p[0])) if p else ()
isB=lambda p:all(p.count(x)%2==0 for x in p if x%2==0)
isC=lambda p:all(p.count(x)%2==0 for x in p if x%2==1)
def dom(a,b):
    s=t=0
    for i in range(max(len(a),len(b))):
        s+=a[i] if i<len(a) else 0; t+=b[i] if i<len(b) else 0
        if s<t: return False
    return True
def collapse(p,ok):
    c=[q for q in parts(sum(p)) if ok(q) and dom(p,q)]; m=[q for q in c if all(dom(q,r) for r in c)]; assert len(m)==1; return m[0]
if __name__=='__main__':
    from so9_all import TABLE
    d2={}
    for rho in parts(8):
        if not isC(rho): continue
        a=collapse(tr(tuple(sorted(rho+(1,),reverse=True))),isB)
        up=collapse((rho[0]+1,)+rho[1:],isB); b=tr(up); assert a==b,(rho,a,b)      # Barbasch-Vogan: transpose of the B-collapse of rho^+
        d2.setdefault(a,[]).append(rho)
    for a,l in sorted(d2.items(),reverse=True): print(a,'<-',l)
    for lam,q,e,opt in TABLE:
        if e or any(T=='u' for T,_,_ in q) or any(q[i][0]!='c' and q[i+1][0]!='c' for i in range(len(q)-1)) or any(q[i][0]=='c'==q[i+1][0] for i in range(len(q)-1)): continue
        rho=tuple(sorted((len(q)-i for i,(T,r,f) in enumerate(q) for _ in range(f)),reverse=True)); assert isC(rho) and rho in d2[lam],(lam,rho); print('chain of',lam,'has boxes rho =',rho,'and dual orbit',lam)
