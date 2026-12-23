"""Refined check of the SO/Sp quivers of the table: the flux q of the first SO(2) node is a topological charge and
should be the so(9) weight along e1.  For every charge q = 0..K compare the monopole sum at fixed q with the exact
Hilbert series of the orbit graded by that weight.     Usage: python3 grade9.py 5   (through t^10)"""
import sys
import so9_all
from so9_all import TABLE,show,o
from graded import graded_exact
full_node=so9_all.node
def node_with_fixed_charge(q):
    """replacement for so9_all.node: on its first call (node 0 of the chain) keep only the flux q (fluxes are stored doubled)"""
    first=[True]
    def node(T,r,f,s,B,K,refl=False):
        P,V,C=full_node(T,r,f,s,B,K,refl)
        if first[0]:
            first[0]=False; keep=P[:,0]==2*q; return P[keep],V[keep],C[keep]
        return P,V,C
    return node
def charge_series(nodes,edges,opt,q,K):
    n=len(nodes); common=opt.get('common',()); reflections=[()]+([common] if common else []); total=[0]*(K+1)
    for shift in opt.get('shifts',[(0,)*n]):
        for refl in reflections:
            so9_all.node=node_with_fixed_charge(q)
            for e,v in so9_all.sector(nodes,edges,shift,K,[2*K]*n,refl).items():
                assert e%4==0 or v==0
                total[e//4]+=v
    so9_all.node=full_node
    return [x//len(reflections) for x in total]
if __name__=='__main__':
    K=int(sys.argv[1]); checked=differ=0
    for lam,nodes,edges,opt in TABLE:
        if nodes[0][0]!='d': continue
        edges=edges or o(nodes); exact=graded_exact(lam,K)
        bad=[q for q in range(K+1) if charge_series(nodes,edges,opt,q,K)!=[exact[k].get(q,0) for k in range(K+1)]]
        checked+=1; differ+=bool(bad)
        print(lam,show(nodes,edges),'DIFFERS for charges %s'%bad if bad else 'agrees for charges 0..%d through t^%d'%(K,2*K),flush=True)
    print(checked,'quivers,',differ,'differ')
