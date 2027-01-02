"""shortest list of basic moves between two formulas (breadth-first from both ends)"""
from moves import moves
from normal_form import key
import time
def joined(A,B,tl=20,limit=4000):
    """names of the basic moves on a shortest path from A to B, or None"""
    a,b=key(A),key(B)
    if a==b: return []
    pr=[{a:None},{b:None}]; th=[{a:A},{b:B}]; fr=[[a],[b]]; t0=time.time()
    def path(k,d):
        L=[]
        while pr[d][k] is not None: k,nm=pr[d][k]; L.append(nm)
        return L
    while fr[0] or fr[1]:
        d=0 if fr[0] and (not fr[1] or len(fr[0])<=len(fr[1])) else 1; nx=[]
        for k in fr[d]:
            for nm,t in moves(*th[d][k]):
                kk=key(t)
                if kk[0]=='degenerate' or kk in pr[d]: continue
                pr[d][kk]=(k,nm); th[d][kk]=t; nx.append(kk)
                if kk in pr[1-d]: return path(kk,0)[::-1]+path(kk,1)
                if time.time()-t0>tl or len(pr[d])>limit: return None
        fr[d]=nx
    return None
