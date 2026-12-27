"""quivers.json: one record for every orbit with the list of its quivers.  load() gives them as Python lists, save() writes the file, text() writes one quiver as a line.
nodes   d r, b r, c r, u r, a r = SO(2r), SO(2r+1), Sp(r), U(r), U(r) with an adjoint; [f] = box
edges   i-j ordinary, i=j ordinary counted twice, i>j and i<j double, i>>j and i<<j triple, open side at the long node
target  name of the orbit whose series is compared (the same for (4,4) and (5,1,1,1), for example)
copies  the lattice copies that are summed: 1 = half-odd fluxes on this node; allowed = number of allowed copies
literature  numbers of the references in the note, 'rule' = given by the general construction, not found in print
box     true: the boxes on nodes that can be half-odd sit at the end of a double edge (label f/2)
kind    '' tree, 'refl' chain with a common reflection on the two nodes 'reflection', 'loop' one closed loop, 'third' triple edge with U(3) fluxes in Z, Z+1/3, Z-1/3"""
import json,os,re
FILE=os.path.join(os.path.dirname(os.path.abspath(__file__)),'quivers.json')
def nodes(s): return [(m[1],int(m[2]),int(m[3] or 0)) for m in (re.match(r'([dbcua])(\d+)(?:\[(\d+)\])?$',w) for w in s.split())]
def edges(s): return [(int(m[1]),int(m[3]),m[2]) for m in (re.match(r'(\d+)(-|>>|<<|>|<|=)(\d+)$',w) for w in s.split())]
def copies(s): return [tuple(int(x) for x in w) for w in s.split()]
def snodes(N): return ' '.join('%s%d%s'%(T,r,'[%d]'%f if f else '') for T,r,f in N)
def sedges(E): return ' '.join('%d%s%d'%(i,s,j) for i,j,s in E)
def scopies(S): return ' '.join(''.join(map(str,s)) for s in S)
def load():
    R=json.load(open(FILE)); out=[]
    for r in R:
        Q=[dict(N=nodes(q['nodes']),E=edges(q['edges']),sh=copies(q['copies']),box='box' if q.get('box') else None,allowed=q['allowed'],lit=q.get('literature',''),kind=q.get('kind',''),ortho=tuple(q.get('reflection',()))) for q in r['quivers']]
        out.append(dict(n=r['n'],lam=tuple(r['partition']),D=r['D'],special=r['special'],normal=r['normal'],target=r['target'],same_as=r.get('same_quivers_as'),quivers=Q))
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
            if q.get('ortho'): z['reflection']=list(q['ortho'])
            Q.append(json.dumps(z))
        z=dict(n=r['n'],partition=list(r['lam']),D=r['D'],special=r['special'],normal=r['normal'],target=r['target'])
        if r.get('same_as'): z['same_quivers_as']=r['same_as']
        h=json.dumps(z)
        o.append(h[:-1]+', "quivers": ['+('\n  '+',\n  '.join(Q) if Q else '')+']}')
    open(FILE,'w').write('[\n'+',\n'.join(o)+'\n]\n')
