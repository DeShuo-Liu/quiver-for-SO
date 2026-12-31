"""Quivers with a U(r) node whose fluxes have an even sum:  H = (H(+) + H(-))/2, where H(-) has the sign (-1)^(sum of the fluxes of this node).
The closure of (3,2^(2k),1^(2j+1)) in so(2n) is the quotient of the closure of (2^(2k+2),1^(2j+1)) in so(2n+1) by the reflection of the last coordinate.  The balanced
unitary quiver of the second one is  U(1) - U(2) - ... - U(2k+2) - ... - U(2k+2) => U(k+1)  with one flavour on the first U(2k+2) node (on U(k+1) if j = 0), and the
reflection is the sign (-1)^(charge of the short node).  This file compares H with the orbit to all orders in t."""
import subprocess,os
import paths12,orbits12
from ao import line,orb,P
from quivers import snodes,sedges
def runs(jobs):
    """jobs: (nodes, edges, copies, bit mask of the nodes with the sign) -> values at the two points, summed over the copies"""
    p=subprocess.run([os.path.join(paths12.HERE,'allords')],input='\n'.join(line(i,N,E,sh)+'|%d'%sg for i,(N,E,sh,sg) in enumerate(jobs))+'\n',capture_output=True,text=True); assert p.returncode==0,p.stderr
    out=[]
    for l in p.stdout.splitlines(): v=[tuple(int(y) for y in w.split(',')) for w in l.split(' :')[1].split()]; out.append(tuple(sum(x[i] for x in v)%P for i in (0,1)))
    return out
def even(N,E,sh,node):
    h=pow(2,P-2,P); a,b=runs([(N,E,sh,0),(N,E,sh,1<<node)]); return tuple((x+y)*h%P for x,y in zip(a,b))
def balanced(k,j):
    """nodes and edges of the quiver above; the short node is the last one"""
    n=2*k+2+j; r=[min(i+1,2*k+2) for i in range(n-1)]+[k+1]; f=2*k+1 if j else n-1
    return [('u',x,int(i==f)) for i,x in enumerate(r)],[(i,i+1,'>' if i==n-2 else '-') for i in range(n-1)]
if __name__=='__main__':
    for k in range(1,4):
        for j in range(0,5):
            M=4*k+4+2*j+1
            if M>15: continue
            N,E=balanced(k,j); z=[(0,)*len(N)]; big=(2,)*(2*k+2)+(1,)*(2*j+1); small=(3,)+(2,)*(2*k)+(1,)*(2*j+1)
            print('so(%d) %s: all integer fluxes %s;  so(%d) %s: even sum on the short node %s   | %s | %s'%(M,big,runs([(N,E,z,0)])[0]==orb(big),M-1,small,even(N,E,z,len(N)-1)==orb(small),snodes(N),sedges(E)),flush=True)
