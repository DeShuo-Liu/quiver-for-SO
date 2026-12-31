"""Statements about the chain that follow from the list of Kraft and Procesi, checked on all partitions of so(5) to so(16) and sp(2) to sp(7).
1. The nodes that lose rank from la to an orbit mu of codimension 2 below it form a run, and the closure has two branches along mu exactly if the run starts and ends with an Sp node.
2. Every non-normal closure has an Sp(k) node with exactly 2k flavours between the two parts x > y."""
from higgs import *
from orbits import allowed, parts, steps, transpose, very_even


def below(a, b):
    s = t = 0
    for i in range(max(len(a), len(b))):
        s += a[i] if i < len(a) else 0; t += b[i] if i < len(b) else 0
        if t > s: return False
    return True


def dim_orbit(ty, la):
    N = sum(la); q = sum(x*x for x in transpose(la)); odd = sum(p % 2 for p in la)
    return (N*(N-1)//2-(q-odd)//2) if ty != 'C' else (N*(N+1)//2-(q+odd)//2)


tot = two = bad = normal = 0
for ty, Ns in (('B', range(5, 16, 2)), ('D', range(6, 17, 2)), ('C', range(4, 15, 2))):
    for N in Ns:
        Ps = [p for p in parts(N) if allowed(ty, p)]
        for la in Ps:
            r = ranks(la)+[0]; flavours = [i for i in range(1, la[0]) if not is_o(ty, i) and r[i-1]+r[i+1] == 2*r[i]]; st = steps(ty, la)
            for x, y, mu, J in st: assert all(i in flavours for i in range(y+1, x, 2))
            if not very_even(ty, la): bad += bool(st); normal += bool(flavours) and not st
            for mu in Ps:
                if la != mu and dim_orbit(ty, la)-dim_orbit(ty, mu) == 2 and below(la, mu):
                    a, b = ranks(la), ranks(mu); b += [0]*(len(a)-len(b)); run = [i for i in range(1, len(a)) if a[i] > b[i]]; branches = mu in [s[2] for s in st]
                    assert run == list(range(run[0], run[-1]+1)) and (not is_o(ty, run[0]) and not is_o(ty, run[-1])) == branches; tot += 1; two += branches
print('%d degenerations of codimension 2, two branches along %d of them, always exactly if the run starts and ends with Sp' % (tot, two))
print('%d non-normal closures (not very even), all with an Sp(k) node with exactly 2k flavours; %d normal closures also have such a node' % (bad, normal))
