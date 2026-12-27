"""filter for the candidates of the search programs: series through t^8 and t^10 of every group of half-odd copies, against the closures and covers that the line names; with "all" the rest is tested to all orders
usage: python3 hit12.py [show] [all] files"""
import sys,re,subprocess,os; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[os.path.join(HERE,'..','exact'),HERE]
from hits import NS,COV,test
from math import comb
def target(w,K):
    """coefficients of t^0..t^K, for some covers only those that are known"""
    if w in COV:
        c=COV[w]
        if 'tseries' in c: return tuple(c['tseries'][:K+1])
        s=c['series']; return tuple(s[i//2] if i%2==0 else 0 for i in range(min(K+1,2*len(s))))
    D,n=NS[w]; s=[sum(n[j]*comb(2*D-1+i-j,i-j) for j in range(min(i,len(n)-1)+1)) for i in range(K//2+1)]
    return tuple(s[i//2] if i%2==0 else 0 for i in range(K+1))
def run(L,K):
    p=subprocess.run([HERE+'/trunc12',str(K)],input='\n'.join(L)+'\n',capture_output=True,text=True); assert p.returncode==0,p.stderr; R=[]
    for l,o in zip(L,p.stdout.splitlines()):
        H={}
        for x in o[len(l):].split(' ; ')[1:]:
            m,v=x.strip().split(':')
            if v not in('frac','neg'): H[int(m)]=[int(y) for y in v.split(',')]
        R.append(H)
    return R
def hits(l,H,K):
    """[(orbit or cover, group of copies)] that agree through t^K.  All coefficients are >= 0, so a group is only enlarged while its sum stays below the target; copies that start above t^K are not added"""
    who=sorted(set(re.sub(r'\{.*?\}','',x) for x in re.split(r',(?=sp)',l.split('|')[0].strip()))); o=[]
    if 0 not in H: return o
    for w in who:
        if w not in NS and w not in COV: continue
        T=target(w,K); le=lambda s: all(a<=b for a,b in zip(s,T))
        if not le(H[0]): continue
        A={m for m in H if m and le([a+b for a,b in zip(H[0],H[m])])}; N=[m for m in A if any(H[m])]; S={frozenset([0]):tuple(H[0])}; st=list(S)
        while st:
            g=st.pop()
            if S[g][:len(T)]==T: o.append((w,sorted(g))); continue
            for x in N:
                if x in g: continue
                h=g|{y^x for y in g}
                if h in S or not h<=A|{0}: continue
                s=tuple(sum(H[m][k] for m in h) for k in range(K+1))
                if le(s): S[h]=s; st.append(h)
    return o
if __name__=='__main__':
    for f in [a for a in sys.argv[1:] if a not in('show','all')]:
        L=[l.strip() for l in open(f) if l.strip()]; n=len(L); ok=0; show='show' in sys.argv
        if L and not show: L=[l for l,H in zip(L,run(L,6)) if hits(l,H,6)]     # most candidates already fail at t^6
        for l,H in zip(L,run(L,8) if L else []):
            h=hits(l,H,8)
            if h:
                ok+=1; print('   through t^8:',h,'|',l.split('|',1)[1])
                if not hits(l,run([l],10)[0],10): print('   differs at t^10')
                elif 'all' in sys.argv: _,st,e=test(l); print('   to all orders:',e or 'no' if 'ok' in st else st)
            elif show: print('   ',H,'|',l.split('|',1)[1])
        print(os.path.basename(f),n,'candidates,',ok,'agree through t^8')
