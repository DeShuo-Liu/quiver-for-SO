"""What the full allowed lattice gives for the nine quivers that sum a part of it: series through t^8 of every subgroup of copies that contains the ones used."""
import paths
from fractions import Fraction as F
import copies                                                                 # ../fine_fluxes; here also for odd powers of t
src=open(copies.__file__).read(); a="return None if any(y for i,y in enumerate(v) if i%X) else v[::X]"; assert a in src
ns={'__name__':'copies_all'}; exec(compile(src.replace(a,"return X,v"),'copies_all','exec'),ns); allowed,Copy=ns['allowed'],ns['Copy']
from allorders import series
from quivers import load
R=load(); K=4
REF={}
for n,lam in [(5,(2,2,1)),(6,(2,2,1,1)),(9,(2,2,2,2,1)),(10,(2,2,2,2,1,1)),(11,(2,2,2,2,1,1,1)),(8,(2,2,2,2)),(8,(3,2,2,1)),(10,(3,2,2,1,1,1)),(9,(2,2)+(1,)*5),(7,(2,2,1,1,1)),(8,(2,2)+(1,)*4)]: REF[tuple(series(lam,K))]='so(%d) %s'%(n,lam)
REF[(1,52,1053,12376,100776)]='min F4'
for r in R:
    for i,q in enumerate(r['quivers']):
        if q['kind']=='refl' or q['allowed'] in (None,len(q['sh'])) or q['kind']=='third': continue
        N,E,sh=q['N'],q['E'],q['sh']; S={}
        nbk={i:[N[(set(e[:2])-{i}).pop()] for e in E if i in e[:2]] for i in range(len(N))}
        N=[('u',1,f) if (T,r)==('d',1) and all(t in 'bc' or (t=='d' and rr>1) for t,rr,_ in nbk[i]) else (T,r,f) for i,(T,r,f) in enumerate(N)]
        A=[tuple(x) for x in allowed(N,E,{})]
        bad=[x for x in A if any(z.denominator>2 and N[i][0] not in 'ua' for i,z in enumerate(x))]
        if bad: print(r['n'],r['lam'],i,q['N'],q['E'],'SO(2) with finer fluxes next to a U or SO(2) node',bad[:2]); continue
        for x in A: S[x]=Copy(N,E,x).series(K)
        base={tuple(F(z,2) for z in s) for s in sh}; add=lambda x,y:tuple((a+b)%1 for a,b in zip(x,y))
        subs=set()
        def close(G):
            G=set(G)
            while True:
                H=G|{add(x,y) for x in G for y in G}
                if H==G: return frozenset(G)
                G=H
        subs.add(close(base)); todo=[close(base)]
        while todo:
            g=todo.pop()
            for x in A:
                if x not in g:
                    h=close(g|{x})
                    if h not in subs: subs.add(h); todo.append(h)
        print('so(%d)'%r['n'],r['lam'],'no.',i+1,'copies used %d of %d'%(len(sh),len(A)))
        for g in sorted(subs,key=len):
            v={}
            for x in g:
                X,c=S[x]
                for i_,y in enumerate(c):
                    if y: v[F(2*i_,X)]=v.get(F(2*i_,X),0)+y
            ev=tuple(v.get(F(2*k),0) for k in range(K+1)); odd={str(k):y for k,y in sorted(v.items()) if k.denominator>1 or k%2}
            print('    %d copies:'%len(g),ev,REF.get(ev,'') if not odd else 'other powers of t: %s'%list(odd.items())[:3],'fluxes',sorted({str(z) for x in g for z in x}))
