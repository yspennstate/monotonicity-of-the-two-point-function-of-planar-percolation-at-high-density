"""Exact bounds at p = 1/10:  P((0,0) <-> (5,0)) < P((0,0) <-> (3,3)).

Upper bound: union over self-avoiding paths, enumerated up to 11 steps; longer paths
have at least 13 steps (parity) and there are at most 4*3^(l-1) paths with l steps.
Lower bound: the exact connection probability inside the 4 x 4 box."""
from fractions import Fraction as F
from itertools import product

P = F(1, 10)


def paths(target, limit):
    count = [0] * (limit + 1)
    def go(x, y, l, seen):
        if (x, y) == target:
            count[l] += 1
            return
        if l + abs(x - target[0]) + abs(y - target[1]) > limit:
            return
        for c in ((x + 1, y), (x - 1, y), (x, y + 1), (x, y - 1)):
            if c not in seen:
                go(*c, l + 1, seen | {c})
    go(0, 0, 0, frozenset({(0, 0)}))
    return count


def box(size, a, b):
    """Exact probability of a <-> b in the size x size box: integer weights 1 (open), 9 (closed)."""
    v = [(x, y) for y in range(size) for x in range(size)]
    idx = {c: i for i, c in enumerate(v)}
    edges = [(idx[x, y], idx[c]) for x, y in v for c in ((x + 1, y), (x, y + 1)) if c in idx]
    last = {}
    for i, e in enumerate(edges):
        for u in e:
            last[u] = i
    last[idx[a]] = last[idx[b]] = len(edges)
    states = {tuple(range(size * size)): 1}
    for i, (u, w) in enumerate(edges):
        new = {}
        for s, weight in states.items():
            t = tuple(s[u] if c == s[w] else c for c in s)
            for st, wt in ((s, 9 * weight), (t, weight)):
                ren, out = {}, []
                for k, c in enumerate(st):      # forget vertices that are finished
                    out.append(-1 if last[k] <= i else ren.setdefault(c, k))
                key = tuple(out)
                new[key] = new.get(key, 0) + wt
        states = new
    good = sum(w for s, w in states.items() if s[idx[a]] == s[idx[b]])
    return F(good, 10 ** len(edges))


count = paths((5, 0), 11)
head = sum(c * P ** l for l, c in enumerate(count))
tail = 4 * 3 ** 12 * P ** 13 / (1 - 9 * P * P)
upper = head + tail
lower = box(4, (0, 0), (3, 3))
print('self-avoiding paths to (5,0) by length:', count)
print('upper bound for (5,0):', upper, '=', float(upper))
print('lower bound for (3,3):', lower, '=', float(lower))
assert upper < lower
print('upper < lower')
