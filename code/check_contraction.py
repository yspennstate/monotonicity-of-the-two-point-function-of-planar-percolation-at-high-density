"""Random test of the column contraction on configurations with a closed outer circuit.

All edges outside a finite box are open.  For every configuration in which 0 and
b = (N,0) lie in one finite cluster, or in two finite adjacent clusters C, D with C in
the unbounded part of the complement of D, and for every good column k that is not
excluded by a second long closed component, the statements used in the proof are tested."""
import random
import sys
from collections import Counter

H, PAD = 7, 6


def nb(v):
    x, y = v
    return (x + 1, y), (x - 1, y), (x, y + 1), (x, y - 1)


def E(u, v):
    return (u, v) if u < v else (v, u)


class Conf:
    """closed: set of closed primal edges; x0..x1 is the box in x."""
    def __init__(self, closed, x0, x1):
        self.closed, self.x0, self.x1 = closed, x0, x1

    def inbox(self, v):
        return self.x0 <= v[0] <= self.x1 and -H <= v[1] <= H

    def cluster(self, s):
        """cluster of s, or None when it reaches the outside of the box"""
        seen, todo = {s}, [s]
        while todo:
            u = todo.pop()
            for v in nb(u):
                if v not in seen and E(u, v) not in self.closed:
                    if not self.inbox(v):
                        return None
                    seen.add(v)
                    todo.append(v)
        return seen

    def filled(self, S):
        """S with its finite holes"""
        lo, hi = self.x0 - 1, self.x1 + 1
        s = (lo, -H - 1)
        seen, todo = {s}, [s]
        while todo:
            u = todo.pop()
            for v in nb(u):
                if v not in seen and v not in S and lo <= v[0] <= hi and abs(v[1]) <= H + 1:
                    seen.add(v)
                    todo.append(v)
        return {(x, y) for x in range(lo, hi + 1) for y in range(-H - 1, H + 2)} - seen

    def dual_components(self):
        """components of closed dual edges, given as sets of primal edges"""
        at = {}
        for e in self.closed:
            for d in dual(e):
                at.setdefault(d, []).append(e)
        seen, out = set(), []
        for e in self.closed:
            if e in seen:
                continue
            comp, todo = {e}, [e]
            while todo:
                f = todo.pop()
                for d in dual(f):
                    for g in at[d]:
                        if g not in comp:
                            comp.add(g)
                            todo.append(g)
            seen |= comp
            out.append(comp)
        return out


def dual(e):
    """end points of the dual edge, coordinates shifted by (1/2,1/2)"""
    (x, y), (u, v) = e
    return ((x, y - 1), (x, y)) if u == x + 1 else ((x - 1, y), (x, y))


def outer(F):
    return {E(u, v) for u in F for v in nb(u) if v not in F}


def col(e):
    return e[0][0]      # vertical edge over x=j, or horizontal edge from j to j+1


def contract(conf, k):
    new = set()
    for (x, y), (u, v) in conf.closed:
        if x == u:
            if x == k:
                continue
            s = 0 if x < k else 1
            new.add(((x - s, y), (u - s, v)))
        elif x < k:
            new.add(((x, y), (u, v)))
        elif x > k:
            new.add(((x - 1, y), (u - 1, v)))
    return Conf(new, conf.x0, conf.x1 - 1)


def sample(N, rng):
    x0, x1 = -PAD, N + PAD
    A = {(x, 0) for x in range(N + 1)}
    for _ in range(rng.choice((0, 0, 1, 1, 2, 3, 5, 9))):
        u = rng.choice(sorted(A))
        v = rng.choice(nb(u))
        if x0 < v[0] < x1 and abs(v[1]) < H - 1:
            A.add(v)
    if rng.random() < .5:           # thicken a stretch
        a, b = sorted(rng.sample(range(-2, N + 3), 2))
        t = rng.randint(0, 2)
        A |= {(x, y) for x in range(a, b + 1) for y in range(-rng.randint(0, 1), t + 1)}
    closed = set(outer(A))
    inside, outside = rng.choice((0, .03, .1)), rng.choice((0, .03, .08))
    for x in range(x0 - 1, x1 + 1):
        for y in range(-H - 1, H + 1):
            for v in ((x + 1, y), (x, y + 1)):
                e = E((x, y), v)
                if e in closed:
                    continue
                if x == x0 - 1 or y == -H - 1 or v[0] > x1 or v[1] > H:
                    continue
                q = inside if (x, y) in A and v in A else outside
                if rng.random() < q:
                    closed.add(e)
    if rng.random() < .6:           # a vertical cut
        c = rng.randrange(-1, N + 1)
        short = rng.random() < .6   # only the edges inside A
        for y in range(-3, 4):
            if short and not ((c, y) in A and (c + 1, y) in A):
                continue
            closed.add(((c, y), (c + 1, y)))
            if rng.random() < .1:
                c = max(-1, min(N, c + rng.choice((-1, 1))))
                closed.add(((c + 1, y), (c + 1, y + 1)))
    return Conf(closed, x0, x1)


def test(conf, N, stat):
    n = N - 1
    o, b = (0, 0), (N, 0)
    C, D = conf.cluster(o), conf.cluster(b)
    if C is None or D is None:
        return
    A = C | D
    case = 'E' if C == D else 'W'
    J = {E(u, v) for u in D for v in nb(u) if v in C} if case == 'W' else set()
    if case == 'W' and (not J or C & conf.filled(D)):
        return
    fA, fD = conf.filled(A), conf.filled(D)
    gA, gD = outer(fA), outer(fD)
    assert gA <= conf.closed and gD <= conf.closed
    comps = conf.dual_components()
    K = set().union(*(c for c in comps if c & gA or c & gD))
    cnt = Counter(col(e) for e in K)
    B = len(K) - 2 * n
    bj = {j: cnt[j] - (2 if 1 <= j <= n else 0) for j in range(-40, N + 40)}
    assert min(bj.values()) >= 0 and sum(bj.values()) == B
    good = []
    for k in range(1, n + 1):
        s, ok = 0, bj[k + 1] == 0
        for m in range(0, k + 39):
            s += bj[k - m]
            ok = ok and 2 * s <= m
        if ok:
            good.append(k)
    assert n - len(good) <= 3 * B
    stat[case] += 1
    for k in good:
        bad = False
        for c in comps:
            if c & K:
                continue
            for (x, y), (u, v) in c:
                if y == v == 0 and ((u <= 0 and len(c) >= 2 * (k - u)) or
                                    (x >= N and len(c) >= 2 * (x + 1 - k))):
                    bad = True
        if bad:
            stat[case + ' excluded'] += 1
            continue
        S = {v for v in fA if v[0] == k}
        lo, hi = min(S)[1], max(S)[1]
        assert len(S) == hi - lo + 1
        for (x, y) in fA:                       # cone claim
            if x < k:
                assert lo - (k - 1 - x) <= y <= hi + (k - 1 - x)
        new = contract(conf, k)
        C1, D1 = new.cluster(o), new.cluster((n, 0))
        assert C1 is not None and D1 is not None
        if case == 'E':
            assert C1 == D1
            stat['E contracted'] += 1
            continue
        assert C1 != D1
        assert bool(C & S) != bool(D & S)
        J1 = {E(u, v) for u in D1 for v in nb(u) if v in C1}
        if C & S:
            sh = lambda v: (v[0] - 1, v[1])
            assert min(D)[0] >= k + 2 and D1 == {sh(v) for v in D}
            assert {E(sh(u), sh(v)) for u, v in J} <= J1
            stat['W contracted, C crosses'] += 1
        else:
            assert max(C)[0] <= k - 2 and C1 == C and J <= J1
            assert all(v in fD for v in D1 if v[0] <= k - 1)
            stat['W contracted, D crosses'] += 1


if __name__ == '__main__':
    trials = int(sys.argv[1]) if len(sys.argv) > 1 else 6000
    rng = random.Random(20261222)
    stat = Counter()
    for _ in range(trials):
        N = rng.randint(6, 16)
        test(sample(N, rng), N, stat)
        if sys.stderr.isatty() is False and _ % 100 == 99:
            print(_ + 1, dict(stat), file=sys.stderr, flush=True)
    for key in sorted(stat):
        print('%-28s %d' % (key, stat[key]))
    print('no violation in %d random configurations' % trials)
