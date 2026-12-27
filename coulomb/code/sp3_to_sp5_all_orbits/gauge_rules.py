"""The two rules (dimension h and flavour algebra of the Higgs branch) for the quivers with only ordinary and x2 edges: which partition rho of so(2n+1) or of sp(n) fits.  e nodes: Sp(r) with a hypermultiplet in the traceless antisymmetric representation"""
import quivers
from dual_partitions import table,metaplectic
def rules(N,E):
    U=lambda x:x[0]=='u' or (x[0]=='d' and x[1]==1)
    dim=[2*r+1 if T=='b' else 2*r for T,r,f in N]; got=[f for T,r,f in N]; t=a=0; big=[]
    G={'b':lambda r:r*(2*r+1),'c':lambda r:r*(2*r+1),'e':lambda r:r*(2*r+1),'d':lambda r:r*(2*r-1),'u':lambda r:r*r}
    for i,j,s in E:
        m=2 if s=='=' else 1; got[i]+=m*(N[j][1] if U(N[i]) and U(N[j]) else dim[j]); got[j]+=m*(N[i][1] if U(N[i]) and U(N[j]) else dim[i])
        if U(N[i]) or U(N[j]): t+=1; a+=m-1
        elif m==2:
            if (N[i][0] in 'ce')!=(N[j][0] in 'ce'): t+=1
            else: a+=1
    h4=0
    for (T,r,f),dd,g in zip(N,dim,got):
        h4+=dd*g+dd*f-4*(1 if U((T,r)) and T=='d' else G[T](r))            # an edge is shared by its two ends, a box counts in full
        if T=='e': h4+=4*(r*(2*r-1)-1); a+=1
        if U((T,r)): t-=1
        if f:
            if U((T,r)): t+=1; a+=f==2; big+=[f] if f>2 else []
            elif T in 'ce': t+=f==2; a+={3:1,4:2}.get(f,0); big+=[f] if f>4 else []
            else: a+=f==2; big+=[5] if f==4 else []
    return h4/4,(t,a,big)
C={5:[('(2,2,2,2,1,1)~0',(2,2,2,2,1,1),'c1 d3 c2 d2 c1 d1 d2 c2 | 0-1 1-2 2-3 3-4 4-5 4-6 6-7 7-1'),('(4,2,1,1,1,1)~0',(4,2,1,1,1,1),'c1 d3 c2 d2 c1 c1 d1 c1 d2 c2 | 0-1 1-2 2-3 3-4 4=5 5-6 5=7 7-8 8-9 9-1')],
   4:[('(4,2,1,1)~0',(4,2,1,1),'d2[2] c2 d3 c1 c2 d2[2] | 0-1 1-2 2-3 2-4 4-5'),('(4,2,1,1)~0',(4,2,1,1),'d1 c1 d2 c1 c1 d2 c1 d1 c1 c1 | 0-1 1-2 2-3 3=4 4-5 5-6 6-7 2-8 8=9 9-5'),
      ('(2,2,2,2)~0',(2,2,2,2),'d1 c1 d2 c1 c1 d2 c1 d1 | 0-1 1-2 2-3 2-4 3-5 4-5 5-6 6-7'),('(2,2,2,2)~0',(2,2,2,2),'b1 c2[1] d3 c1 c2[1] b1 | 0-1 1-2 2-3 2-4 4-5')],3:[('(4,2)~0',(4,2),'d1 c1 d2 c1 c1 c1 d1 | 0-1 1-2 2-3 2-4 3=5 4=5 5-6')]}
import re
def parse(s):
    a,b=s.split('|'); N=[]
    for w in a.split():
        m=re.match(r'([a-z])(\d+)(?:\[(\d+)\])?$',w); N.append((m[1],int(m[2]),int(m[3] or 0)))
    return N,[(int(x),int(y),k) for x,k,y in re.findall(r'(\d+)(\D)(\d+)',b)]
if __name__=='__main__':
    bad=0
    def show(n,name,lam,N,E,extra=''):
        global bad
        h,f=rules(N,E); same=lambda h2,f2:h2==h and tuple(f2[:2])==f[:2] and sorted(f2[2])==sorted(f[2])
        fit=[(r,'of so(%d)'%(2*n+1)+('' if s else ', not special')) for r,s,h2,f2 in table(n).get(tuple(lam),[]) if same(h2,f2)]
        fit+=[(r,'of sp(%d)'%n) for r,h2,(t,a,b) in metaplectic(n).get(tuple(lam),[]) if b in('','b') and same(h2,(t,a,[5] if b else []))]
        bad+=not fit; print('sp%d'%n,name,extra,'h=%g u1^%d su2^%d %s'%(h,f[0],f[1],f[2] or ''),'|',fit or 'NO PARTITION FITS')
    for r in quivers.load():
        for k,q in enumerate(r['quivers']):
            if all(s in '-=' for i,j,s in q['E']): show(r['n'],r['lam'],r['lam'],q['N'],q['E'],'no.%d copies %d of %d %s'%(k+1,len(q['sh']),q['allowed'],q['kind']))
    for n in C:
        for nm,lam,s in C[n]: show(n,nm,lam,*parse(s),'double cover')
    print('quivers that fit no partition:',bad)
