"""quivers.json: one record for every orbit of so(12) and so(13) with the list of its quivers.  The format is that of ../so5_to_so11_all_orbits/quivers.py, with
kind    '' tree, 'refl' chain with a common reflection on the nodes 'reflection' (two or three), 'loop' one closed loop, 'even' tree in which the fluxes of the node 'even'
        have an even sum (even12.py)
The first quiver of every orbit is its chain of SO and Sp nodes."""
import json,os
import paths12
from quivers import nodes,edges,copies,snodes,sedges,scopies
FILE=os.path.join(paths12.HERE,'quivers.json')
def load():
    out=[]
    for r in json.load(open(FILE)):
        Q=[dict(N=nodes(q['nodes']),E=edges(q['edges']),sh=copies(q['copies']),box='box' if q.get('box') else None,allowed=q['allowed'],lit=q.get('literature',''),kind=q.get('kind',''),ortho=tuple(q.get('reflection',())),even=q.get('even')) for q in r['quivers']]
        out.append(dict(n=r['n'],lam=tuple(r['partition']),D=r['D'],special=r['special'],normal=r['normal'],quivers=Q))
    return out
def save(R):
    o=[]
    for r in R:
        Q=[]
        for q in r['quivers']:
            z=dict(nodes=snodes(q['N']),edges=sedges(q['E']),copies=scopies(q['sh']),allowed=q['allowed'])
            if q['lit']: z['literature']=q['lit']
            if q['box']: z['box']=True
            if q['kind']: z['kind']=q['kind']
            if q['ortho']: z['reflection']=list(q['ortho'])
            if q['even'] is not None: z['even']=q['even']
            Q.append(json.dumps(z))
        h=json.dumps(dict(n=r['n'],partition=list(r['lam']),D=r['D'],special=r['special'],normal=r['normal'])); o.append(h[:-1]+', "quivers": ['+'\n  '+',\n  '.join(Q)+']}')
    with open(FILE,'w') as f: f.write('[\n'+',\n'.join(o)+'\n]\n')
