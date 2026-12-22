# Check: the so(N+1) chain  ...b_k(T) - c_k(s)[b0] - d_k(q)...  restricted to s=T (or s=q)
# has the same 2*Delta as  ...b_k(T) ~ d_k(q)...  (reduced edge).  Only the terms that involve s matter.
import random
def pm(x,y): return abs(x+y)+abs(x-y)
def Vc(m): return -2*sum(pm(m[i],m[j]) for i in range(len(m)) for j in range(i+1,len(m)))-4*sum(map(abs,m))
def Eoc_b(T,s): return sum(pm(a,b) for a in T for b in s)+sum(map(abs,s))   # b_k(T)-c_k(s), zero weight counted
def Eoc_d(q,s): return sum(pm(a,b) for a in q for b in s)                    # d_k(q)-c_k(s)
def wavy(T,q):  return sum(pm(a,b) for a in T for b in q)
random.seed(1); bad=0
for k in (1,2,3,4,5):
    for _ in range(2000):
        T=[random.randint(-6,6) for _ in range(k)]; q=[random.randint(-6,6) for _ in range(k)]
        for s in (T,q):
            lhs=Vc(s)+Eoc_b(T,s)+sum(map(abs,s))+Eoc_d(q,s)
            if lhs!=wavy(T,q): bad+=1
print('mismatches:',bad)
