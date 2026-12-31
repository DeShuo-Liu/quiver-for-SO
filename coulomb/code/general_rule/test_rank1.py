"""(3,1^(N-3)): all nodes have rank 1 and neighbouring Sp(1)[2] nodes occur.  Compares the monopole formula with the exact closure series through x^K, K = 120.
exact: the closure is the Z2 quotient of the minimal orbit closure of so(N+1), whose functions of degree k form the so(N+1) module with highest weight k*theta; the Z2 even part is checked through the numerator on file (series.py)."""
import sys; 
import quiver as Q
from series import numerator
P=(1<<61)-1; K=120
def chainseries(N):
    l=(3,)+(1,)*(N-3); node,G=Q.so_chain(l); assert all(v[1]==(1 if v[0]=='Sp' else 2) for v in node.values()); refl={i for g in G for i in g}; T=2*K
    cur={0:[1]+[0]*T}
    for n in range(2,N):
        i=N-n; new={}
        if i not in node: continue
        t=node[i][0]; o=t=='SO' and i not in refl                  # connected SO(2): P = 1/(1-x), flux -m and m
        for m in range(0,T+1):
            s=[0]*(T+1); any_=False
            for q,a in cur.items():
                e=abs(m-q)
                if e+m>T: continue
                any_=True
                for y in range(T+1-e): s[y+e]+=a[y]
            if not any_: continue
            step=2 if (m or o) else 4                               # x = t^2 : 1/(1-x) or 1/(1-x^2)
            for y in range(step,T+1): s[y]+=s[y-step]
            if o and m: s=[2*y for y in s]
            new[m]=s
        cur=new
    tot=[0]*(T+1)
    for q,a in cur.items():
        for y in range(T+1-q): tot[y+q]+=a[y]
    assert not any(tot[1::2]); return tot[::2]
for N in (6,7,8):
    l=(3,)+(1,)*(N-3); a=chainseries(N); D=Q.dimorb('so',l)//2; n=numerator('orbit_series','so',N,l,D); s=[n[i] if i<=D else 0 for i in range(K+1)]; s=[x if x<P//2 else x-P for x in s]
    for _ in range(2*D):
        for i in range(1,K+1): s[i]+=s[i-1]
    print(l,Q.quiver('so',l),'numerator',n,'equal through t^%d:'%(2*K),a==s)
