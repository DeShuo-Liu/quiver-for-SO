"""TikZ drawing of a quiver, all coordinates in cm.  A node is an open circle with its group next to it, a box is a flavour, a prime marks the nodes whose fluxes can be
half-odd together.  No colour.  From the note on so(5) to so(11), with Sp(r) nodes that have a loop (letter e), double edges counted twice (R, L), closed loops with given
positions and the exchange of two paths."""
import os,sys; sys.path.append(os.path.dirname(os.path.abspath(__file__)))
from layout import place,flip,nbrs
from math import hypot
def basis(sh): return [s for s in sh if any(s)]                          # at most two copies: the primed nodes
R=lambda x:('%.3f'%x).rstrip('0').rstrip('.') if '.' in '%.3f'%x else '%.3f'%x
pt=lambda p:'(%s,%s)'%(R(p[0]+0.0),R(p[1]+0.0))
def lab(x,mk='',o=False):
    T,r,f=x; g={'d':r'\SO(%d)'%(2*r),'b':r'\SO(%d)'%(2*r+1),'c':r'\Sp(%d)'%r,'u':r'\U(%d)'%r,'a':r'\U(%d)'%r,'e':r'\Sp(%d)'%r}[T]
    return (g.replace(r'\SO',r'\Ort') if o else g)+mk
def line(a,b,k):
    """k parallel lines from a to b"""
    d=hypot(b[0]-a[0],b[1]-a[1]); n=(-(b[1]-a[1])/d,(b[0]-a[0])/d); o=[]
    for s in {1:(0,),2:(1,-1),3:(1.5,0,-1.5)}[k]: o.append(r'%s--%s'%(pt((a[0]+0.047*s*n[0],a[1]+0.047*s*n[1])),pt((b[0]+0.047*s*n[0],b[1]+0.047*s*n[1]))))
    return r'\draw '+' '.join(o)+';'
def head(a,b,p=0.5,w=0.13,l=0.12):
    """chevron from the long node a to the short node b"""
    d=hypot(b[0]-a[0],b[1]-a[1]); t=((b[0]-a[0])/d,(b[1]-a[1])/d); n=(-t[1],t[0]); m=(a[0]+p*(b[0]-a[0]),a[1]+p*(b[1]-a[1]))
    back=(m[0]-l/2*t[0],m[1]-l/2*t[1]); tip=(m[0]+l/2*t[0],m[1]+l/2*t[1])
    return r'\draw %s--%s--%s;'%(pt((back[0]+w*n[0],back[1]+w*n[1])),pt(tip),pt((back[0]-w*n[0],back[1]-w*n[1])))
def pic(N,E,sh,box=False,ortho=(),dx=1.0,pos=None,H=0.42,bracket=None,width=None,exchange=None):
    n=len(N); nb=nbrs(n,E)
    if pos is None and width:                                                # spacing: dx, or less if the quiver would be wider than width
        x_=[p[0] for p in place(N,E).values()]; dx=min(dx,width/max(1e-9,max(x_)-min(x_)))
        if any(len(nb[i])==3 and len(nb[j])==3 for i,j,s in E): dx=max(dx,1.12)
    if pos is None:
        P=flip(N,E,place(N,E)); x0=min(p[0] for p in P.values()); P={i:(p[0]-x0,p[1]) for i,p in P.items()}
        up=any(p[1]==1.45 for p in P.values()); Y={0:0.0,1:H,-1:-H,1.45:0.62}; P={i:(dx*p[0],Y[p[1]]) for i,p in P.items()}
    else: P={i:(dx*p[0],p[1]) for i,p in pos.items()}
    if pos is None:                                                          # more room for a x2 or double edge on the leg of a fork
        for i,j,e in E:
            if e!='-' and abs(P[i][1]-P[j][1])>0.2 and 0.62 not in (P[i][1],P[j][1]):
                c,o_=(i,j) if abs(P[i][1])<abs(P[j][1]) else (j,i); sd=1 if P[o_][0]>P[c][0] else -1
                P={k:((p[0]+sd*0.3) if abs(p[1])>0.2 and (p[0]-P[c][0])*sd>0 else p[0],p[1]) for k,p in P.items()}; break
        x0=min(p[0] for p in P.values()); P={i:(p[0]-x0,p[1]) for i,p in P.items()}
    xs=[p[0] for p in P.values()]; g=basis(sh); o=[]; lo,hi=-0.36,0.1
    for i,j,s in E:
        a,b=P[i],P[j]
        if s in '-=':
            o.append(line(a,b,1))
            if s=='=':
                if a[0]==b[0]: o.append(r'\tm{%s}{%s}'%(R(a[0]+0.17),R((a[1]+b[1])/2))); continue
                d=hypot(b[0]-a[0],b[1]-a[1]); nn=(-(b[1]-a[1])/d,(b[0]-a[0])/d); nn=nn if nn[1]>=0 else (-nn[0],-nn[1]); w_=0.5 if a[1]==b[1] or a[0]==b[0] else 0.36 if abs(a[1])>abs(b[1]) else 0.64; o.append(r'\tm{%s}{%s}'%(R(a[0]+w_*(b[0]-a[0])+0.13*nn[0]),R(a[1]+w_*(b[1]-a[1])+0.13*nn[1])))
        else:
            two=s in 'RL'; s={'R':'>','L':'<'}.get(s,s)
            if s in ('<','<<'): a,b=b,a
            o+=[line(a,b,len(s)+1),head(a,b,0.5 if a[1]==b[1] or a[0]==b[0] else 0.4 if abs(a[1])>abs(b[1]) else 0.6)]
            if two: o.append(r'\tm{%s}{%s}'%(R((a[0]+b[0])/2),R((a[1]+b[1])/2+0.2)))
    for i,(T,r,f) in enumerate(N):
        x,y=P[i]; mk=''.join("'"*(k+1) for k,v in enumerate(g) if v[i]); l=lab(N[i],mk,i in ortho); half=any(v[i] for v in g)
        ends=len(nb[i])<=1; Lx=[P[j][0]-x for s,j in nb[i] if abs(P[j][1]-y)>0.2]; side=0
        if y==0 and len(nb[i])==3 and Lx and (all(v<0 for v in Lx) or all(v>0 for v in Lx)): side=-1 if Lx[0]>0 else 1      # label of a branching node away from the legs
        single=y in (H,-H) and ends                                          # end of a leg
        out=-1 if (nb[i] and P[nb[i][0][1]][0]>x+1e-6) else 1
        # label
        if y==H: o.append(r'\la{%s}{%s}{%s}'%(R(x),R(y),l)); hi=max(hi,y+0.36)
        elif y in (0.62,0.7): o.append(r'\lr{%s}{%s}{%s}'%(R(x),R(y),l)); hi=max(hi,y+0.1)
        else: o.append(r'\lb{%s}{%s}{%s}'%(R(x+0.11*side),R(y),l)); lo=min(lo,y-0.36)
        # loop and box
        if T in 'ae':
            if f or abs(y)>0: q=(x+out*0.42,y); o.append(r'\draw %s .. controls %s and %s .. %s;'%(pt((x,y)),pt((x+out*0.62,y+0.27)),pt((x+out*0.62,y-0.27)),pt((x,y))))
            else: o.append(r'\draw %s .. controls %s and %s .. %s;'%(pt((x,y)),pt((x-0.27,y+0.62)),pt((x+0.27,y+0.62)),pt((x,y)))); hi=max(hi,0.5)
        if f:
            dbl=box and half; F=f//2 if dbl else f; assert not dbl or f%2==0
            if single: q=(x+out*0.45,y)
            elif y==H: q=(x,y-0.42)
            else: q=(x,y+0.45); hi=max(hi,y+0.55)
            if dbl: q=(q[0]+0.12*(q[0]-x),q[1]+0.12*(q[1]-y)+(0.05 if not single else 0)); hi=max(hi,q[1]+0.1); o+=[line((x,y),q,2),head((x,y),q,0.5,0.11,0.1)]
            else: o.append(line((x,y),q,1))
            o.append(r'\bo{%s}{%s}{%d}'%(R(q[0]),R(q[1]),F))
        o.append(r'\nd{%s}{%s}'%(R(x),R(y)))
    if bracket:
        a,b=sorted(P[i][0] for i in bracket[0]); y=lo-0.05; o.append(r'\draw[thin] (%s,%s)--(%s,%s)--(%s,%s)--(%s,%s);\node[font=\scriptsize,inner sep=0pt] at (%s,%s) {$%s$};'%(R(a),R(y),R(a),R(y-0.1),R(b),R(y-0.1),R(b),R(y),R((a+b)/2),R(y-0.29),bracket[1])); lo=y-0.4
    if exchange: o.append(r'\draw[<->,thin] (%s,-0.15)--(%s,0.3);\node[font=\scriptsize,inner sep=0pt,anchor=west] at (%s,0) {$\Z_2$};'%((R(dx*exchange),)*2+(R(dx*exchange+0.1),)))
    # circles last, so that they cover the lines
    o=[x for x in o if not x.startswith(r'\nd')]+[x for x in o if x.startswith(r'\nd')]
    return r'\q{%s}{%s}{%s}'%(R(lo-0.07),R(hi+0.07),''.join(o))
MACROS=r'''\newcommand{\q}[3]{\begin{tikzpicture}[baseline=-2.5pt,x=1cm,y=1cm]\path (0,#1) (0,#2);#3\end{tikzpicture}}
\newcommand{\nd}[2]{\node[circle,draw=black,fill=white,inner sep=0pt,minimum size=5.3pt] at (#1,#2) {};}
\newcommand{\lb}[3]{\node[font=\scriptsize,inner sep=0pt] at (#1,{#2-0.265}) {$#3$};}
\newcommand{\la}[3]{\node[font=\scriptsize,inner sep=0pt] at (#1,{#2+0.265}) {$#3$};}
\newcommand{\lr}[3]{\node[font=\scriptsize,inner sep=0pt,anchor=west] at ({#1+0.14},#2) {$#3$};}
\newcommand{\bo}[3]{\node[rectangle,draw=black,fill=white,font=\tiny,inner sep=1.1pt,minimum size=6.3pt] at (#1,#2) {#3};}
\newcommand{\tm}[2]{\node[font=\tiny,inner sep=0pt] at (#1,#2) {$\times2$};}
'''
