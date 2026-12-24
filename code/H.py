"""Run H directly on the variable graph.

H colors a given graph. The direct experiment calls H on the product graph.
P.py calls the same H on the base graph and lifts both colorings.
"""

# Run file (F5) for H only. Command-line arguments take precedence.
CASES = ["4601_goc", "A2"]    # Use "all" for all 83 graphs.
OUTPUT_DIR = "work/H"
N_JOBS = 1

if __name__ == "__main__":
    import sys
    from pathlib import Path

    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from run import main

    raise SystemExit(main("H", __doc__, cases=CASES, output_dir=OUTPUT_DIR, jobs=N_JOBS))

import numpy as np
from numba import njit
from numpy import int32 as I
from numpy import uint64 as U


def run_H(n, edges, m, batch):
    """Expand the n-vertex base graph and compute H-1 and H-2 in one run."""
    variable_graph = csr(n, edges, m)
    return H(variable_graph, batch, width=m)


def H(graph, batch, *, width=1, vertex_keys=1):
    """Return the initial and final color vectors on this graph and the attempt log.

    For tie-breaking, vertex i has (node, component) = divmod(i, width).
    A vertex tie uses the minimum of vertex_keys consecutive component keys.
    A color tie uses just the vertex's own component.
    """
    if batch not in range(8):
        raise ValueError("Expected batch 0 to 7")
    ptr, adj = graph
    n = len(ptr) - 1
    s = 30000 + 1000 * batch
    attempts = []

    def one(seed, sl, first, K):
        # A failed prefix of the ID order is sufficient. Otherwise extend to all n.
        lim = n if first or sl else min(n, 512)
        while True:
            seq = order(ptr, adj, sl, seed, lim, width, vertex_keys)
            ok, used, steps, colors = attempt(ptr, adj, seq, K, seed, first, width)
            if not ok or lim == n:
                break
            lim = min(n, lim * 16)
        attempts.append(
            [
                "init" if first else "compression",
                0 if first else K,
                seed,
                "SL" if sl else "ID",
                int(ok),
                steps,
                used,
            ]
        )
        return ok, used, colors

    best = n + 1
    # Stage 1. Keep the first minimum across three pairs of first-fit attempts.
    for seed in range(s, s + 3):
        for sl in [False, True]:
            # Unlimited first-fit. Grow scratch space on demand without changing the order.
            cap = min(n, 32 * width)
            while True:
                ok, used, colors = one(seed, sl, True, cap)
                if ok:
                    break
                if cap == n:
                    raise ValueError("Unexpected failure of unlimited first-fit")
                attempts.pop()
                cap = min(n, cap * 2)
            if used < best:
                best = used
                bestcol = colors
    initial = bestcol
    # Stage 2. A new target starts again with the first SL seed.
    while best > 1:
        for sl in [True, False]:
            for seed in range(s + 100, s + 150):
                ok, used, colors = one(seed, sl, False, best - 1)
                if ok:
                    best = used
                    bestcol = colors
                    break
            if ok:
                break
        if not ok:
            break

    return initial, bestcol, attempts


@njit(inline="always")
def mix(x):
    x = U(x) + U(0x9E3779B97F4A7C15)
    x = (x ^ (x >> U(30))) * U(0xBF58476D1CE4E5B9)
    x = (x ^ (x >> U(27))) * U(0x94D049BB133111EB)
    return x ^ (x >> U(31))


@njit(inline="always")
def key(seed, u, side, c, stream):
    return mix(
        U(seed)
        ^ mix(U(u + 1) * U(0x123456789ABCDEF))
        ^ mix(U(side + 3) * U(0x7192ABCD))
        ^ mix(U(c + 7) * U(0x5129CBAA))
        ^ mix(U(stream + 1) * U(0x97642711))
    )


def debruijn():
    t = np.zeros(64, dtype=I)
    for i in range(64):
        t[((1 << i) * 0x03F79D71B4CB0A89 >> 58) & 63] = i
    return t


idx = debruijn()


@njit(inline="always")
def firstbit(b):
    return idx[((b & (U(0) - b)) * U(0x03F79D71B4CB0A89)) >> U(58)]


@njit(inline="always")
def remove(x, pos, lo, hi, head, nxt, prv):
    b = pos[x]
    a = prv[x]
    d = nxt[x]
    if a == -1:
        head[b] = d
        if d == -1:
            j = b >> 6
            lo[j] ^= U(1) << U(b & 63)
            if not lo[j]:
                hi[j >> 3] ^= U(1) << U(j & 7)
    else:
        nxt[a] = d
    if d != -1:
        prv[d] = a


@njit(inline="always")
def add(x, b, pos, lo, hi, head, nxt, prv):
    h = head[b]
    nxt[x] = h
    prv[x] = -1
    if h != -1:
        prv[h] = x
    else:
        j = b >> 6
        hi[j >> 3] |= U(1) << U(j & 7)
        lo[j] |= U(1) << U(b & 63)
    head[b] = x
    pos[x] = b


@njit(cache=True)
def order(ptr, adj, sl, seed, lim, width, vertex_keys):
    """SL: reverse minimum-degree removal. ID: maximum incidence first."""
    # Scores select the bucket. Compare full unsigned keys in the winning bucket.
    n = len(ptr) - 1
    maxd = np.max(ptr[1:] - ptr[:-1])
    pos = np.empty(n, dtype=I)
    k = np.empty(n, dtype=U)
    nxt = np.empty(n, dtype=I)
    prv = np.empty(n, dtype=I)
    head = np.full(512 * (maxd + 1), -1, dtype=I)
    hi = np.zeros(maxd + 1, dtype=U)
    lo = np.zeros(8 * (maxd + 1), dtype=U)
    o = np.empty(lim, dtype=I)
    for i in range(n):
        node, component = divmod(i, width)
        ki = key(seed, node, component, 0, 1)
        for offset in range(1, vertex_keys):
            ki = min(ki, key(seed, node, component + offset, 0, 1))
        k[i] = ki
        deg = ptr[i + 1] - ptr[i] if sl else maxd
        b = (deg << 9) + I(ki >> U(55))
        add(i, b, pos, lo, hi, head, nxt, prv)
    deg = 0 if sl else maxd
    for t in range(lim):
        while hi[deg] == 0:
            deg += 1
        j = (deg << 3) + firstbit(hi[deg])
        b = (j << 6) + firstbit(lo[j])
        u = head[b]
        v = nxt[u]
        while v != -1:
            if k[v] < k[u] or (k[v] == k[u] and v < u):
                u = v
            v = nxt[v]
        o[lim - 1 - t if sl else t] = u
        remove(u, pos, lo, hi, head, nxt, prv)
        pos[u] = -1
        for ix in range(ptr[u], ptr[u + 1]):
            w = adj[ix]
            b = pos[w]
            if b < 0:
                continue
            remove(w, pos, lo, hi, head, nxt, prv)
            b -= 512
            add(w, b, pos, lo, hi, head, nxt, prv)
            deg = min(deg, b >> 9)
    return o


@njit(inline="always")
def find(d, x):
    r = x
    while d[r] >= 0:
        r = d[r]
    while x != r:
        p = d[x]
        d[x] = r
        x = p
    return r


@njit(cache=True)
def attempt(ptr, adj, o, K, seed, first, width):
    # For a vertex u of color c the cell u*K+d represents its component
    # in the subgraph induced by colors c and d. A singleton has value -1.
    n = len(ptr) - 1
    colors = np.full(n, -1, dtype=I)
    forest = np.full(n * K, -1, dtype=I)
    stamp = np.zeros(n * K, dtype=I)
    used = 0
    count = np.zeros(K, dtype=I)
    nn = np.empty(1 + np.max(ptr[1:] - ptr[:-1]), dtype=I)
    blocked = np.full(K, -1, dtype=I)
    repeats = np.full(K, -1, dtype=I)
    for t in range(len(o)):
        u = o[t]
        q = 0
        has_repeat = False
        for ix in range(ptr[u], ptr[u + 1]):
            v = adj[ix]
            d = colors[v]
            if d >= 0:
                if blocked[d] == t:
                    has_repeat = True
                    repeats[d] = t
                blocked[d] = t
                nn[q] = v
                q += 1
        best = -1
        bk = U(0)
        for c in range(min(K, used + 1) if first else K):
            if blocked[c] == t:
                continue
            ck = U(0)
            if not first:
                if best >= 0 and count[c] > count[best]:
                    continue
                ck = key(seed, u // width, u % width, c, 2)
                if best >= 0 and count[c] == count[best] and ck >= bk:
                    continue
            # A new two-color cycle requires two neighbors of the same color.
            ok = True
            if has_repeat and count[c] > 0:
                mark = t * K + c + 1
                for i in range(q):
                    v = nn[i]
                    if repeats[colors[v]] != t or forest[v * K + c] == -1:
                        continue
                    r = find(forest, v * K + c)
                    if stamp[r] == mark:
                        ok = False
                        break
                    stamp[r] = mark
            if ok:
                best = c
                bk = ck
                if first:
                    break
        if best < 0:
            return False, used, t, colors
        colors[u] = best
        count[best] += 1
        used = max(used, best + 1)
        for i in range(q):
            v = nn[i]
            a = find(forest, u * K + colors[v])
            b = find(forest, v * K + best)
            assert a != b
            if forest[a] > forest[b]:
                a, b = b, a
            forest[a] += forest[b]
            forest[b] = a
    return True, used, len(o), colors


@njit(cache=True)
def csr(n, edges, m):
    """Build adjacency for G (m=1) or its lexicographic product with K_m."""
    deg = np.full(m * n, m - 1, dtype=I)
    for u, v in edges:
        for j in range(m):
            deg[u * m + j] += m
            deg[v * m + j] += m
    ptr = np.zeros(m * n + 1, dtype=I)
    ptr[1:] = np.cumsum(deg)
    p = ptr[:-1].copy()
    adj = np.zeros(ptr[-1], dtype=I)
    for u in range(m * n):
        for b in range(m):
            if b != u % m:
                adj[p[u]] = (u // m) * m + b
                p[u] += 1
    for u, v in edges:
        for a in range(m):
            for b in range(m):
                x = u * m + a
                y = v * m + b
                adj[p[x]] = y
                p[x] += 1
                adj[p[y]] = x
                p[y] += 1
    return ptr, adj
