"""The links between quivers that need more than the basic moves of moves.py.
Every function starts from one quiver of the lists, replaces pieces of it (links.py; the old piece is found exactly, or an error is raised), and returns the new formula.
CHAINS: {(algebra, n, partition): [(from, to, names of the moves used, function)]}.  The new formula equals quiver `to` up to basic moves; connect.py looks for them."""
from links import *; from load import *; from normal_form import nodes
R={(r['alg'],r['n'],tuple(r['partition'])):r['quivers'] for r in load()}
o=(1,)
def fx(q,i): return flux(i,nodes(q['nodes']))
def fo(q,i): return [{v:1} for v in fx(q,i)]
def ren(q,s): return {a:fx(q,i) for a,i in s.items()}
X=[{'Tx_%d'%i:1} for i in range(3)]
T6R={'p':['Tp_0'],'q':['Tq_0'],'r':['Tr_0','Tr_1'],'y':['Ty_0','Ty_1']}
TAIL=dict(p=0,q=1,r=2,y=3,b=4,k=5)
S=lambda L,c=1: {x:c for x in L}
def Q(k,i): return R[k][i-1]
# ---------- triality of so(8) on the levels so(2)..so(7)
def t5111(): q=Q(('so',8,(5,1,1,1)),1); return T1(quiver(q),ren(q,TAIL),[{},{}])
def t33111(): q=Q(('so',9,(3,3,1,1,1)),1); return T1(quiver(q),ren(q,TAIL),[fo(q,6)[0],{}])
def t24_12(): q=Q(('so',12,(2,)*4+o*4),1); return T1(quiver(q),ren(q,dict(p=8,q=7,r=6,y=5,b=4,k=3)),fo(q,2))
def t24_11(): q=Q(('so',11,(2,)*4+o*3),1); return T3(quiver(q),ren(q,dict(p=0,q=1,r=2,y=3,k=4,z=5)),fo(q,6)[0])
def a24_9(): q=Q(('so',9,(2,)*4+o),1); return A2(quiver(q),ren(q,dict(p=0,q=1,r=2,z=3)),fo(q,4)[0])
# ---------- triality, then the other end
def t26(k): q=Q(k,1); f=T2(quiver(q),ren(q,TAIL),fo(q,6)); f=split4(f,fx(q,6),fx(q,7)[0],fx(q,8)[0]); f=E1(f,{'s':['Ts_0','Ts_1'],'v':['Sa_0'],'w':['Su_0']},X); return A1(f,T6R,X,'A')
def t24_13(even=False):
    q=Q(('so',13,(2,)*4+o*5),1); f=E23(T1(quiver(q),ren(q,TAIL),fo(q,6)),ren(q,dict(Z=6,r=7,q=8,p=9)),X)
    if even: f=congruence(f,sc(add(S(['Jm_0','Jm_1']),{'Tx_0':2}),H))
    return A1(f,T6R,X,'A')
def t26_13(even=False):
    q=Q(('so',13,(2,)*6+o),1); d=ren(q,dict(Z=6,r=7,q=8,p=9)); d['s']=['Ts_0','Ts_1','Ts_2']; f=E23(T4(quiver(q),ren(q,TAIL),fo(q,6)),d,X,'J',True)
    if even: f=congruence(f,sc(add(S(['Jm_0','Jm_1','Jm_2']),{'Je_0':-6}),H))
    return A1(f,T6R,X,'A')
def t3322():
    """(3^2,2^2) of so(10) = (2^6) of so(12) with one SO(2) flux equal to zero; ends at no. 2 of (2^6) with the charge condition J_b=J_g, see reflected()"""
    q=Q(('so',10,(3,3,2,2)),1); f=T2(quiver(q),ren(q,TAIL),fo(q,6)); z=fx(q,6); A,B=ab([{z[0]:1},{z[1]:1}])
    f=swap(f,{'q':fx(q,7)},{'q':('c',1,2)},[('q','Z','-')],{'U':('d',1,0)},[('U','A','-'),('U','B','-')],{'Z':('o',fo(q,6)),'A':('o',[A]),'B':('o',[B])},{'U':A})
    f=subst(f,['a_0','b_0'],{z[0]:{'a_0':1,'b_0':1},z[1]:{'a_0':1,'b_0':-1}},{'a_0':A,'b_0':B}); return A1(E1c(f,{'s':['Ts_0','Ts_1'],'v':['a_0']},X,'U_0'),T6R,X,'A')
def restrict(f,var,form):
    """the formula on the sublattice var = form (all fluxes integer)"""
    T=[(add({k:v for k,v in g.items() if k!=var},sc(form,g[var])) if var in g else g,c,r) for g,c,r in f.T]; return F([v for v in f.V if v!=var],T,[g for g in f.G if var not in g],f.N)
def reflected():
    """quiver no. 2 of (2^6), nodes h-d-c-a with legs b, g[2].  Exchanges of two NS5 branes at the nodes a, c, d, h turn the condition (sum on b)+(sum on g)=(sum on a) into (flux of h)=0, and that is no. 2 of (3^2,2^2)."""
    q=Q(('so',12,(2,)*6),2); g=quiver(q); b,G,a,c,d,h=[fx(q,i) for i in (1,5,0,2,3,4)]
    start=restrict(g,b[1],add(add(S(a),S(G,-1)),{b[0]:-1}))
    zero=F([v for v in g.V if v!=h[0]],[({k:v for k,v in f.items() if k!=h[0]},c_,r) for f,c_,r in g.T],[x for x in g.G if h[0] not in x],g.N)
    return start,zero
# ---------- sp(n)
def s222():
    q=Q(('sp',3,(2,2,2)),2); f=split4(quiver(q),fx(q,2),fx(q,3)[0],fx(q,4)[0]); f=fuse2(f,{'Sa_0':1},{'Sb_0':1},'Su_0','Sv_0'); return S3(f,{'a':['Sa_0'],'b':['Sb_0'],'c':fx(q,1),'w':fx(q,0)},'fm_0')
def two(q):
    f=split4(quiver(q),fx(q,2),fx(q,1)[0],fx(q,0)[0],'A'); return split4(f,fx(q,4),fx(q,5)[0],fx(q,6)[0],'B')
LEGS={'a':['Aa_0'],'b':['Ab_0'],'c':['Ba_0'],'d':['Bb_0']}
def s22211():
    q=Q(('sp',4,(2,2,2,1,1)),3); f=fuse2(two(q),{'Aa_0':1},{'Ab_0':1},'Au_0','Av_0','f'); f=fuse2(f,{'Ba_0':1},{'Bb_0':1},'Bu_0','Bv_0','g'); return S4(f,dict(LEGS,e=fx(q,3)),'fm_0','gm_0')
def s2222():
    q=Q(('sp',4,(2,2,2,2)),2); f=fuse2(two(q),{'Aa_0':1},{'Ba_0':1},'Au_0','Bu_0','f'); f=fuse2(f,{'Ab_0':1},{'Bb_0':1},'Av_0','Bv_0','g'); f,n=S5(f,dict(LEGS,y=fx(q,3)),'fm_0','gm_0')
    return A1split(f,{'m':['fm_0'],'k':['gm_0'],'w':['fw_0'],'v':['gw_0'],'y':['sY_0','sY_1']},n,'A')
def s3311():
    q=Q(('sp',4,(3,3,1,1)),2); f=quiver(q); a,b=fx(q,3)[0],fx(q,4)[0]; f=subst(f,['z_0','z_1'],{a:{'z_0':H,'z_1':H},b:{'z_0':H,'z_1':-H}},{'z_0':{a:1,b:1},'z_1':{a:1,b:-1}})
    return S6(f,ren(q,dict(m=8,r=2,q=1,p=0,R=5,Q=6,P=7)),[{'z_0':1},{'z_1':1}])
# ---------- fusion, for the exotic quivers of the smallest orbits
def fus(k,i,h,g,f_,y,r,zero=False):
    q=Q(k,i); b=fo(q,r); return F6(quiver(q),{'h':fx(q,h),'g':fx(q,g),'f':fx(q,f_),'y':fx(q,y)},[b[0],{}] if zero else b)
def e6():
    q=Q(('sp',6,(2,2)+o*8),2); h=fx(q,5)[0]; f=subst(quiver(q),['hh_0'],{h:{'hh_0':H}},{'hh_0':{h:2}}); return F6(f,{'h':['hh_0'],'g':fx(q,4),'f':fx(q,3),'y':fx(q,2)},fo(q,1),'L',{fx(q,0)[0]:2})
def e10(): q=Q(('so',10,(2,2)+o*6),5); return S2(quiver(q),ren(q,dict(y=3,u=4)),fo(q,0))
def e12(): q=Q(('so',12,(2,2)+o*8),5); f=S2(quiver(q),ren(q,dict(y=1,u=2)),fo(q,0)); return F5(f,ren(q,dict(Y=0,r=3,q=4,p=5)),[{'gs_0':1},{'gs_1':1}])
def e8(): q=Q(('so',8,(2,2)+o*4),5); f=quiver(q); f.G.append({x:Fr(1,3) for x in fx(q,0)}); return S1(f,ren(q,dict(f=0)),fx(q,1))
# ---------- quotients by Z2: the chain of the cover with its reflection
def z8(): q=Q(('so',9,(2,)*4+o),1); return congruence(a24_9(),sc({'Uf_0':2,fx(q,5)[0]:1},H))
def z10(): q=Q(('so',11,(2,)*4+o*3),1); return congruence(t24_11(),sc({'Tx_0':2,fx(q,7)[0]:1},H))
CHAINS={
 ('so',8,(5,1,1,1)):[(1,2,'T1',t5111)], ('so',9,(3,3,1,1,1)):[(1,2,'T1',t33111)], ('so',9,(2,)*4+o):[(1,3,'A2',a24_9)], ('so',11,(2,)*4+o*3):[(1,3,'T3',t24_11)],
 ('so',12,(2,)*4+o*4):[(1,3,'T1',t24_12)], ('so',12,(2,)*6):[(1,2,'T2,1,E1,A1',lambda:t26(('so',12,(2,)*6)))], ('so',11,(3,2,2,2,2)):[(1,2,'T2,1,E1,A1',lambda:t26(('so',11,(3,2,2,2,2))))],
 ('so',13,(2,)*4+o*5):[(1,2,'T1,E2,A1',t24_13)], ('so',13,(2,)*6+o):[(1,2,'T4,E3,A1',t26_13)],
 ('so',8,(3,2,2,1)):[(1,2,'A2 with Z2',z8)], ('so',10,(3,2,2,1,1,1)):[(1,3,'T3 with Z2',z10)], ('so',12,(3,2,2)+o*5):[(1,2,'T1,E2,A1 with Z2',lambda:t24_13(True))], ('so',12,(3,2,2,2,2,1)):[(1,2,'T4,E3,A1 with Z2',lambda:t26_13(True))],
 ('sp',3,(2,2,2)):[(2,1,'1,S3',s222)], ('sp',4,(2,2,2,1,1)):[(3,2,'1,S4',s22211)], ('sp',4,(2,2,2,2)):[(2,1,'1,S5,A1',s2222)], ('sp',4,(3,3,1,1)):[(2,1,'S6',s3311)],
 ('so',12,(2,2)+o*8):[(4,1,'F6',lambda:fus(('so',12,(2,2)+o*8),4,4,3,0,1,2,True)),(5,1,'S2,F5',e12)], ('so',12,(3,)+o*9):[(3,1,'F6',lambda:fus(('so',12,(3,)+o*9),3,2,1,0,3,4))],
 ('so',13,(3,)+o*10):[(104,1,'F6',lambda:fus(('so',13,(3,)+o*10),104,2,1,0,3,4))], ('so',13,(2,2)+o*9):[(21,1,'F6',lambda:fus(('so',13,(2,2)+o*9),21,2,1,0,3,4))],
 ('sp',6,(2,2)+o*8):[(2,1,'F6 with charges',e6)], ('so',10,(2,2)+o*6):[(5,1,'S2',e10)], ('so',8,(2,2)+o*4):[(5,1,'S1',e8)]}
# ---------- (2^4,1^(N-8)) of so(N) for larger N
def rule1(N): return {'nodes':'d1 c1 d2'+' c2[2]'*(N-9)+' d2 c1 d1','edges':' '.join('%d-%d'%(i,i+1) for i in range(N-4)),'copies':'0'*(N-3)}
def rule2(N):
    n=N//2; k=n-4 if N%2 else n-5; u='u1 u2 u3 u4[1]'+' u4'*(k-1); e=['%d-%d'%(i,i+1) for i in range(k+2)]
    return {'nodes':u+(' u2' if N%2 else ' u2 u2'),'edges':' '.join(e+(['%d>%d'%(k+2,k+3)] if N%2 else ['%d-%d'%(k+2,k+3),'%d-%d'%(k+2,k+4)])),'copies':'0'*(k+(4 if N%2 else 5))}
def path(N):
    """T1 on the left part, E2 with M=N-8 on the right part (for N=12 the right part needs only basic moves), A1 on the new tail"""
    q=rule1(N); f=T1(quiver(q),ren(q,TAIL),fo(q,6),'T',True); M=N-8
    if M>4: d=ren(q,dict(Z=6,p=N-4,q=N-5,r=N-6)); d.update({'y%d'%i:fx(q,7+i) for i in range(M-5)}); f=E2(f,d,X,M)
    return A1(f,T6R,X,'A')
