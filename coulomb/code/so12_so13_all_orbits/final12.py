"""search/matches.txt -> classes of quivers up to rewritings (../so5_to_so11_all_orbits/final.py, cls.py, cls2.py) -> one form for each class, with its lattice
                                                                                                                                              -> classes.json, classes.txt"""
import json,os
import paths12
from final import collect,best,ncop,rate,same,text,name_key
from quivers import snodes,sedges,scopies,nodes,edges,copies
H=paths12.HERE
def load():
    """list of (target, nodes, edges, copies, box, number of allowed copies)"""
    return [(q['target'],nodes(q['nodes']),edges(q['edges']),copies(q['copies']),'box' if q['box'] else None,q['allowed']) for q in json.load(open(H+'/classes.json'))]
if __name__=='__main__':
    R=collect(H+'/search/matches.txt'); out=[]
    with open(H+'/classes.txt','w') as f:
        for n in sorted(R,key=name_key):
            O=[]
            for L in R[n]: N,E,sh,box=best(L); O.append((N,E,sh,box,ncop(N,E,sh,box),len(L)))
            O.sort(key=lambda q:(rate(*q[:4]),text(*q[:3]))); print('%s: %d'%(n,len(O)),file=f)
            for N,E,sh,box,a,k in O:
                out.append(dict(target=n,nodes=snodes(N),edges=sedges(E),copies=scopies(sh),box=bool(box),allowed=a)); print('   %-104s %s of %s copies%s%s   (%d forms found)'%(text(N,E,sh),len(sh),a,', box' if box else '',', same-type edge' if same(N,E) else '',k),file=f)
    with open(H+'/classes.json','w') as f: f.write('[\n'+',\n'.join(map(json.dumps,out))+'\n]\n')
    print(len(out),'classes')
