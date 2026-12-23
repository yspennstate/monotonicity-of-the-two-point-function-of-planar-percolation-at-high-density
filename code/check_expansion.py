"""Exact low-order expansions near p = 1 on the square lattice, q = 1 - p.

1. For n = 1, 2: the connection probability of (0,0) and (n,0) is computed as a power
   series in q modulo q^(K+1), K = 2n+6, in a finite box with free and with wired
   boundary.  The free value is a lower bound and the wired value an upper bound for
   the lattice value, for every q.  When the two series agree modulo q^(K+1), the
   lattice probability has the same expansion with an error O(q^(K+1)).
2. The number N_n of connected sets that contain (0,0) and (n,0) and have 2n+6
   boundary edges is counted for n <= 5 and compared with 2 + (n+1)(n+2).
Only the Python standard library is used.
"""
import sys


def series(w, h, a, b, K, wired):
    """Series of P(a <-> b) in the w x h box modulo q^(K+1)."""
    def label(x, y):
        return -1 if wired and (x in (0, w - 1) or y in (0, h - 1)) else None

    def canon(front, ta, tb):
        ren = {-1: -1, None: None}
        out = []
        for c in front + (ta, tb):
            if c not in ren:
                ren[c] = len(ren)
            out.append(ren[c])
        return tuple(out[:-2]), out[-2], out[-1]

    done = [0] * (K + 1)
    states = {((None,) * w, None, None): [1] + [0] * K}
    for y in range(h):
        for x in range(w):
            new = {}
            for (front, ta, tb), poly in states.items():
                up, left = front[x], (front[x - 1] if x else None)
                own = label(x, y)
                own = 10 ** 6 if own is None else own
                f0 = front[:x] + (own,) + front[x + 1:]
                a0 = own if (x, y) == a else ta
                b0 = own if (x, y) == b else tb
                branches = [(f0, a0, b0, up, left, poly)]
                for which in (0, 1):
                    nxt = []
                    for f, sa, sb, u, l, pol in branches:
                        other = u if which == 0 else l
                        if (which == 0 and y == 0) or (which == 1 and x == 0):
                            nxt.append((f, sa, sb, u, l, pol))
                            continue
                        closed = [0] + pol[:-1]
                        opened = [s - t for s, t in zip(pol, closed)]
                        if any(closed):
                            nxt.append((f, sa, sb, u, l, closed))
                        old, keep = f[x], other
                        if old == -1:
                            old, keep = keep, old
                        def mg(c, old=old, keep=keep):
                            return keep if c == old else c
                        nxt.append((tuple(map(mg, f)), mg(sa), mg(sb), mg(u), mg(l), opened))
                    branches = nxt
                for f, sa, sb, u, l, pol in branches:
                    if sa is not None and sa == sb:
                        done = [s + t for s, t in zip(done, pol)]
                        continue
                    live = set(f) | {-1}
                    if (sa is not None and sa not in live) or (sb is not None and sb not in live):
                        continue
                    key = canon(f, sa, sb)
                    if key in new:
                        new[key] = [s + t for s, t in zip(new[key], pol)]
                    else:
                        new[key] = pol
            states = new
    return done


def boundary_size(s):
    return sum((x + dx, y + dy) not in s for x, y in s for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)))


def count_sets(n):
    """Connected sets containing (0,0), (n,0) with exactly 2n+6 boundary edges.
    Such a set has a bounding box with w + h <= n + 3, so w <= n+2 and h <= 2."""
    total = 0
    for x0 in range(-1, 1):
        for y0 in range(-1, 1):
            cells = [(x0 + i, y0 + j) for i in range(n + 2) for j in range(2)]
            for mask in range(1 << len(cells)):
                s = {c for i, c in enumerate(cells) if mask >> i & 1}
                if (0, 0) not in s or (n, 0) not in s:
                    continue
                if min(x for x, _ in s) != x0 or min(y for _, y in s) != y0:
                    continue
                if boundary_size(s) != 2 * n + 6:
                    continue
                seen, todo = {(0, 0)}, [(0, 0)]
                while todo:
                    x, y = todo.pop()
                    for c in ((x + 1, y), (x - 1, y), (x, y + 1), (x, y - 1)):
                        if c in s and c not in seen:
                            seen.add(c)
                            todo.append(c)
                total += len(seen) == len(s)
    return total


if __name__ == '__main__':
    for n in range(1, 6):
        c = count_sets(n)
        print('N_%d =' % n, c, ' formula', 2 + (n + 1) * (n + 2))
        assert c == 2 + (n + 1) * (n + 2)
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    for n in range(1, nmax + 1):
        K = 2 * n + 6
        # A cut that uses the edge of the free box needs more than K closed edges when
        # the two points are n+2 columns and n+3 rows away from the edge of the box.
        res = []
        for m in (n, n + 1):
            width, height = m + 1 + 2 * (n + 2), 2 * (n + 3) + 1
            pts = (n + 3, n + 2), (n + 3, n + 2 + m)
            free = series(height, width, *pts, K, False)
            wire = series(height, width, *pts, K, True)
            print('n =', m, ' box %dx%d' % (width, height), ' mod q^%d' % (K + 1))
            print('  free ', free)
            print('  wired', wire)
            assert free == wire
            res.append(free)
        diff = [s - t for s, t in zip(*res)]
        want = [0] * (2 * n + 4) + [2, -n, 2 * n * n + 5 * n + 6]
        print('tau_%d - tau_%d =' % (n, n + 1), diff)
        assert diff == want
    print('all checks passed')
