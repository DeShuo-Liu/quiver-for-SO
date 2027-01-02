import json,os
B=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','')
from normal_form import form,key,nodes,edges,copies
def load():
    R=[]
    for f,alg in (('so5_to_so11_all_orbits','so'),('so12_so13_all_orbits','so'),('sp3_to_sp5_all_orbits','sp'),('sp6_all_orbits','sp')):
        for r in json.load(open(B+f+'/quivers.json')): r['alg']=alg; R.append(r)
    return R
def theory(q):
    if q.get('kind')=='third': return form(nodes(q['nodes']),edges(q['edges']),copies(q['copies']),None,[[1/3]*3+[0,0]])
    if q.get('reflection'): raise ValueError('reflection')
    ev=q.get('even'); return form(nodes(q['nodes']),edges(q['edges']),copies(q['copies']),([ev] if isinstance(ev,int) else ev) if ev is not None else None)
