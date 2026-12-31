"""Reads every drawing of coulomb/so12_so13_all_orbits_quivers.tex back into a quiver, only from what is drawn: circles, labels, lines, chevrons, x2 marks, loops, boxes and
brackets.  Compares it with quivers.json, the data that the checks use.  usage: python3 readback.py [file.tex]"""
import os,re,sys; H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.dirname(H))
import paths12
from quivers12 import load
from final import basis
from math import hypot
num=r'(-?[\d.]+)'
def parse(s):
    nd=[(float(a),float(b)) for a,b in re.findall(r'\\nd\{%s\}\{%s\}'%(num,num),s)]; n=len(nd)
    near=lambda p,L,d:[i for i,q in enumerate(L) if hypot(p[0]-q[0],p[1]-q[1])<d]
    lab=[None]*n
    for m in re.finditer(r'\\(lb|la|lr|ls)\{%s\}\{%s\}\{((?:[^{}]|\{[^{}]*\})*)\}'%(num,num),s):
        x,y=float(m[2]),float(m[3]); c=[i for i in range(n) if abs(nd[i][0]-x)<0.12 and abs(nd[i][1]-y)<0.08]; assert len(c)==1,(m[0],nd); assert lab[c[0]] is None; lab[c[0]]=m[4]
    assert None not in lab,(lab,s)
    boxes=[(float(a),float(b),int(f)) for a,b,f in re.findall(r'\\bo\{%s\}\{%s\}\{(\d+)\}'%(num,num),s)]
    P=nd+[b[:2] for b in boxes]                                             # end points of lines: circles, then boxes
    E={}; heads=[]; loops=set(); br=None
    for d in re.findall(r'\\draw(?:\[[^\]]*\])? ?([^;]*);',s):
        if 'controls' in d:
            p=[tuple(map(float,x)) for x in re.findall(r'\(%s,%s\)'%(num,num),d)]; c=near(p[0],nd,0.02); assert len(c)==1 and p[0]==p[-1]; loops.add(c[0]); continue
        seg=[[tuple(map(float,x)) for x in re.findall(r'\(%s,%s\)'%(num,num),z)] for z in d.split(' ')]
        if len(seg)==1 and len(seg[0])==3: heads.append(seg[0]); continue   # chevron
        if len(seg)==1 and len(seg[0])==4: br=[seg[0][0][0],seg[0][3][0]]; continue     # bracket
        if len(seg)==1 and len(seg[0])==2 and abs(seg[0][0][0]-seg[0][1][0])<1e-9 and seg[0][0][1]<-0.3 and seg[0][1][1]<-0.3 and not near(seg[0][0],P,0.02): continue      # tick of the bracket
        assert all(len(z)==2 for z in seg),d
        a=tuple(sum(z[0][k] for z in seg)/len(seg) for k in (0,1)); b=tuple(sum(z[1][k] for z in seg)/len(seg) for k in (0,1)); i,j=near(a,P,0.01),near(b,P,0.01); assert len(i)==len(j)==1,(d,i,j,P)
        E[i[0],j[0]]=[len(seg),None,1]
    for h in heads:                                                          # the tip points to the short node
        c=[(k,abs(hypot(P[k[0]][0]-h[1][0],P[k[0]][1]-h[1][1])+hypot(P[k[1]][0]-h[1][0],P[k[1]][1]-h[1][1])-hypot(P[k[0]][0]-P[k[1]][0],P[k[0]][1]-P[k[1]][1]))) for k in E if E[k][0]>1]
        k=min(c,key=lambda x:x[1]); assert k[1]<0.01; k=k[0]; back=((h[0][0]+h[2][0])/2,(h[0][1]+h[2][1])/2); v=(h[1][0]-back[0],h[1][1]-back[1]); w=(P[k[1]][0]-P[k[0]][0],P[k[1]][1]-P[k[0]][1])
        assert E[k][1] is None; E[k][1]='>' if v[0]*w[0]+v[1]*w[1]>0 else '<'
    for a,b in re.findall(r'\\tm\{%s\}\{%s\}'%(num,num),s):
        p=(float(a),float(b)); k=min(E,key=lambda k:hypot((P[k[0]][0]+P[k[1]][0])/2-p[0],(P[k[0]][1]+P[k[1]][1])/2-p[1])); assert E[k][0]==1; E[k][2]=2
    N=[]; sh=[]; ev=None
    for i,l in enumerate(lab):
        m=re.fullmatch(r"\\(SO|Sp|U|Ort)\((\d+)\)('*)|\{\\U\((\d+)\)\}_\{\\rm ev\}|\\U\((\d+)\)_\{\\rm ev\}",l); assert m,l
        if m[1] is None: N.append(['u',int(m[4] or m[5]),0]); sh.append(0); ev=i; continue
        r=int(m[2]); N.append([{'Sp':'c','U':'u'}.get(m[1]) or ('d' if r%2==0 else 'b'),r if m[1] in ('Sp','U') else r//2,0]); sh.append(len(m[3]))
    for i in loops: assert N[i][0]=='u'; N[i][0]='a'
    G=[]
    for (i,j),(k,h,x) in E.items():
        if j>=n or i>=n:
            if i>=n: i,j=j,i; h={'>':'<','<':'>',None:None}[h]
            f=boxes[j-n][2]; assert N[i][2]==0; N[i][2]=2*f if k==2 else f; assert k==1 or (h=='>' and sh[i]); continue
        assert (k>1)==(h is not None); s='-' if k==1 and x==1 else '=' if k==1 else h*(k-1); G.append((i,j,s))
    O=[i for i in range(n) if br and lab[i].startswith(r'\Ort')]
    return [tuple(x) for x in N],G,sh,ev,O,br
norm=lambda E:sorted((i,j,s) if i<j else (j,i,{'>':'<','<':'>','>>':'<<','<<':'>>'}.get(s,s)) for i,j,s in E)
t=open(sys.argv[1] if len(sys.argv)>1 else os.path.join(H,'..','..','..','so12_so13_all_orbits_quivers.tex')).read(); figs=[]; i=0
while True:                                                                  # every \q{..}{..}{..} in the order of the file
    i=t.find(r'\q{',i)
    if i<0: break
    j=i+2; a=[]
    for _ in range(3):
        assert t[j]=='{'; d=0; k=j
        while True:
            d+=(t[k]=='{')-(t[k]=='}'); k+=1
            if d==0: break
        a.append(t[j+1:k-1]); j=k
    if '#' not in a[2]: figs.append(a[2])
    i=j
R=load(); FAM=lambda n,l:l in ((3,)+(1,)*(n-3),(2,2)+(1,)*(n-4)); want=[]
for r in R:
    L=r['quivers']; k=max([i for i,q in enumerate(L) if q['lit']]+[0])+1 if FAM(r['n'],r['lam']) else len(L); want+=[(r,i,q) for i,q in enumerate(L[:k])]
for r in R:
    L=r['quivers']
    if FAM(r['n'],r['lam']): k=max([i for i,q in enumerate(L) if q['lit']]+[0])+1; want+=[(r,i+k,q) for i,q in enumerate(L[k:])]
print(len(figs),'drawings,',len(want),'quivers'); bad=0
for s,(r,i,q) in zip(figs,want):
    N,E,sh,ev,O,br=parse(s); g=basis(q['sh']); mk=[max([k+1 for k,v in enumerate(g) if v[a]]+[0]) for a in range(len(N))]
    ok=N==[tuple(x) for x in q['N']] and norm(E)==norm(q['E']) and sh==mk and ev==q['even'] and O==list(q['ortho'])
    if not ok: bad+=1; print('DIFFERENT',r['n'],r['lam'],i+1,N,q['N'],norm(E),norm(q['E']),sh,mk,ev,q['even'],O,q['ortho'])
assert len(figs)==len(want); print(bad,'drawings differ from the data')
