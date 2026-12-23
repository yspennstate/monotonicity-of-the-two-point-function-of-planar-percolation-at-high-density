"""Exact test of  tau - theta_0 theta_b = (1 + theta_b) T + E[1_W Phi]  on small finite graphs.
The vertex oo is a boundary vertex playing the part of infinity; p = 7/10."""
from fractions import Fraction as F
from itertools import product

p = F(7, 10)


def cluster(s, edges, state, avoid=()):
    seen, todo = {s}, [s]
    while todo:
        u = todo.pop()
        for e, o in zip(edges, state):
            if o and u in e:
                v = e[0] if e[1] == u else e[1]
                if v not in seen and v not in avoid:
                    seen.add(v)
                    if v != 'oo':
                        todo.append(v)
    return frozenset(seen)


def run(edges, a, b):
    wt = lambda s: p ** sum(s) * (1 - p) ** (len(s) - sum(s))
    tau = T = ta = tb = Q = F(0)
    pairs = {}
    for s in product((0, 1), repeat=len(edges)):
        w = wt(s)
        C, D = cluster(a, edges, s), cluster(b, edges, s)
        ia, ib = 'oo' in C, 'oo' in D
        ta += w * ia
        tb += w * ib
        tau += w * (b in C or (ia and ib))
        if not ia and not ib:
            if C == D:
                T += w
            else:
                pairs[C, D] = pairs.get((C, D), 0) + w
    for (C, D), w in pairs.items():
        J = [e for e in edges if (e[0] in D and e[1] in C) or (e[0] in C and e[1] in D)]
        if not J:
            continue
        off = [e for e in edges if e[0] not in D and e[1] not in D]
        phi = F(0)
        for s in product((0, 1), repeat=len(off)):
            reach = set()
            for e in J:
                v = e[0] if e[0] in C else e[1]
                if 'oo' in cluster(v, off, s):
                    reach.add(e)
            phi += wt(s) * (1 - (1 - p) ** len(reach))
        Q += w * phi
    lhs, rhs = tau - ta * tb, (1 + tb) * T + Q
    print(lhs, rhs, lhs == rhs)
    assert lhs == rhs


run([(0, 1), (1, 2), (2, 3), (0, 'oo'), (3, 'oo'), (1, 'oo')], 0, 3)
run([(0, 1), (1, 2), (3, 4), (4, 5), (0, 3), (1, 4), (2, 5), (0, 'oo'), (4, 'oo'), (2, 'oo')], 0, 2)
run([(0, 1), (1, 2), (3, 4), (4, 5), (0, 3), (1, 4), (2, 5), (3, 'oo'), (4, 'oo'), (5, 'oo')], 0, 5)
