"""The chain of SO and Sp nodes for every nilpotent orbit of so(5) to so(11): (N, partition, chain, nodes with a common reflection)."""
import re
S='SO2 Sp1 SO4'
RAW={5:{(5,):S+'[4]',(3,1,1):'SO2 Sp1[1] SO3[2]',(2,2,1):'SO2 SO2'},
6:{(5,1):S+' Sp2[6]',(3,3):'SO2 Sp1 SO4[2] Sp1[2]',(3,1,1,1):'SO2 Sp1[1] SO3 Sp1[3]',(2,2,1,1):'SO2 Sp1[2] SO2'},
7:{(7,):S+' Sp2 SO6[6]',(5,1,1):S+' Sp2[1] SO5[4]',(3,3,1):S+' Sp2[3] SO3',(3,2,2):S+'[2] Sp1 SO2',(3,1,1,1,1):'SO2 Sp1[1] SO3 Sp1 SO3[2]',(2,2,1,1,1):'SO2 Sp1[2] < Sp1/ > SO2'},
8:{(7,1):S+' Sp2 SO6 Sp3[8]',(5,3):S+' Sp2 SO6[2] Sp2[4]',(5,1,1,1):S+' Sp2[1] SO5 Sp2[5]',(4,4):S+' Sp2 SO6[4] Sp1',(3,3,1,1):S+' Sp2[1] SO5[2] Sp1[1]',(3,2,2,1):S+' O4 Sp1 O2',
   (3,1,1,1,1,1):'SO2 Sp1[1] SO3 Sp1 SO3 Sp1[3]',(2,2,2,2):S+'[2] Sp1 SO2',(2,2,1,1,1,1):'SO2 Sp1[1] SO3 Sp1[1] SO2'},
9:{(9,):S+' Sp2 SO6 Sp3 SO8[8]',(7,1,1):S+' Sp2 SO6 Sp3[1] SO7[6]',(5,3,1):S+' Sp2 SO6 Sp3[3] SO5[2]',(5,2,2):S+' Sp2 SO6[2] Sp2 SO4[2]',(4,4,1):S+' Sp2 SO6 SO6[2] Sp1',(5,1,1,1,1):S+' Sp2[1] SO5 Sp2 SO5[4]',
   (3,3,3):S+' Sp2 SO6[2] Sp2[1] SO3',(3,3,1,1,1):S+' Sp2[1] SO5 Sp2[2] SO3',(3,2,2,1,1):S+' Sp2[2] O4 Sp1 O2',(2,2,2,2,1):S+' SO4 Sp1 SO2',(3,)+(1,)*6:'SO2 Sp1[1] SO3 Sp1 SO3 Sp1 SO3[2]',(2,2)+(1,)*5:'SO2 Sp1[1] SO3 Sp1[1] < Sp1/ > SO2'},
10:{(9,1):S+' Sp2 SO6 Sp3 SO8 Sp4[10]',(7,3):S+' Sp2 SO6 Sp3 SO8[2] Sp3[6]',(7,1,1,1):S+' Sp2 SO6 Sp3[1] SO7 Sp3[7]',(5,5):S+' Sp2 SO6 Sp3 SO8[4] Sp2[2]',(5,3,1,1):S+' Sp2 SO6 Sp3[1] SO7[2] Sp2[3]',(5,2,2,1):S+' Sp2 SO6 O6 Sp2 O4[2]',
   (5,)+(1,)*5:S+' Sp2[1] SO5 Sp2 SO5 Sp2[5]',(4,4,1,1):S+' Sp2 SO6 Sp3[2] SO6[2] Sp1',(3,3,3,1):S+' Sp2 SO6 Sp3[3] SO5 Sp1[1]',(3,3,2,2):S+' Sp2 SO6[2] Sp2 SO4 Sp1[2]',(3,3)+(1,)*4:S+' Sp2[1] SO5 Sp2 SO5[2] Sp1[1]',
   (3,2,2,1,1,1):S+' Sp2[2] Sp2[2] O4 Sp1 O2',(3,)+(1,)*7:'SO2 Sp1[1] SO3 Sp1 SO3 Sp1 SO3 Sp1[3]',(2,2,2,2,1,1):S+' Sp2[2] SO4 Sp1 SO2',(2,2)+(1,)*6:'SO2 Sp1[1] SO3 Sp1 SO3 Sp1[1] SO2'},
11:{(11,):S+' Sp2 SO6 Sp3 SO8 Sp4 SO10[10]',(9,1,1):S+' Sp2 SO6 Sp3 SO8 Sp4[1] SO9[8]',(7,3,1):S+' Sp2 SO6 Sp3 SO8 Sp4[3] SO7[4]',(7,2,2):S+' Sp2 SO6 Sp3 SO8[2] Sp3 SO6[4]',(7,)+(1,)*4:S+' Sp2 SO6 Sp3[1] SO7 Sp3 SO7[6]',
   (5,5,1):S+' Sp2 SO6 Sp3 SO8 Sp4[5] SO5',(5,3,3):S+' Sp2 SO6 Sp3 SO8[2] Sp3[1] SO5[2]',(5,3,1,1,1):S+' Sp2 SO6 Sp3[1] SO7 Sp3[2] SO5[2]',(5,2,2,1,1):S+' Sp2 SO6 Sp3[2] O6 Sp2 O4[2]',(5,)+(1,)*6:S+' Sp2[1] SO5 Sp2 SO5 Sp2 SO5[4]',
   (4,4,3):S+' Sp2 SO6 Sp3 SO8[2] SO6 Sp1',(4,4,1,1,1):S+' Sp2 SO6 Sp3[2] Sp3[2] SO6[2] Sp1',(3,3,3,1,1):S+' Sp2 SO6 Sp3[1] SO7[2] Sp2 SO3',(3,3,2,2,1):S+' Sp2 SO6 O6 Sp2 O4 Sp1[2]',(3,3)+(1,)*5:S+' Sp2[1] SO5 Sp2 SO5 Sp2[2] SO3',
   (3,2,2,2,2):S+' Sp2 SO6[2] Sp2 SO4 Sp1 SO2',(3,2,2)+(1,)*4:S+' Sp2[1] SO5 Sp2[1] O4 Sp1 O2',(3,)+(1,)*8:'SO2 Sp1[1] SO3 Sp1 SO3 Sp1 SO3 Sp1 SO3[2]',(2,2,2,2,1,1,1):S+' Sp2[2] Sp2[2] SO4 Sp1 SO2',(2,2)+(1,)*7:'SO2 Sp1[1] SO3 Sp1 SO3 Sp1[1] < Sp1/ > SO2'}}
def parse(s):
    """nodes, edges, copies, nodes with the common reflection; '/' marks a node that can also be half-odd"""
    N=[];E=[];O=[];h=[];sym='-'
    for w in s.split():
        if w in '<>': sym=w; continue
        m=re.match(r'(SO|Sp|O)(\d+)(?:\[(\d+)\])?(/?)$',w); k=int(m[2]); T='c' if m[1]=='Sp' else 'b' if k%2 else 'd'
        if N: E.append((len(N)-1,len(N),sym))
        sym='-'; N.append((T,k if T=='c' else k//2,int(m[3] or 0))); h.append(int(bool(m[4])))
        if m[1]=='O': O.append(len(N)-1)
    return N,E,[(0,)*len(N)]+([tuple(h)] if any(h) else []),tuple(O)
if __name__=='__main__':
    import paths
    from ao import run,orb,P
    from jm import dimorb,special,partitions,ok
    J=[];K=[]
    for n in RAW:
        assert set(RAW[n])=={p for p in partitions(n) if ok('so',p) and max(p)>1},n
        for lam,s in RAW[n].items():
            N,E,sh,O=parse(s); assert sum(x[1] for x in N)==dimorb('so',lam)//2,(lam,s); J.append((N,E,sh,(0,sum(1<<i for i in O)) if O else (0,))); K.append((n,lam,s))
    bad=0
    for (n,lam,s),j,r in zip(K,J,run(J)):
        nm=len(j[3]); v=tuple(sum(x[m][i] for x in r for m in range(nm))*pow(nm,P-2,P)%P for i in (0,1)); t=orb(lam); z=v==t; bad+=not z
        if not z: print(n,lam,s,'FAILS')
    print(len(K),'chains,',bad,'failures')
