"""Check the search budget and both endpoint colorings of a complete run."""

import numpy as np
from H import csr
from inputs.graphs import read
from numba import njit


@njit(cache=True)
def check_pairs(n, edges, color, k):
    """Partition edges by unordered pair of colors and DFS each subgraph independently."""
    nedges = edges.shape[0]
    head = np.full(k * k, -1, np.int32)
    links = np.empty(nedges, np.int32)
    for i in range(nedges):
        u, v = edges[i, 0], edges[i, 1]
        a, b = color[u], color[v]
        if a == b:
            return 1, u, v
        if a > b:
            a, b = b, a
        pair = a * k + b
        links[i] = head[pair]
        head[pair] = i
    # For each color pair, lists of neighbors are rebuilt only for incident vertices.
    first = np.full(n, -1, np.int32)
    nxt = np.empty(2 * nedges, np.int32)
    dst = np.empty(2 * nedges, np.int32)
    touched = np.empty(n, np.int32)
    stack = np.empty(n, np.int32)
    parent = np.full(n, -1, np.int32)
    for pair in range(k * k):
        i = head[pair]
        if i < 0:
            continue
        vertices = 0
        arcs = 0
        while i >= 0:
            u, v = edges[i, 0], edges[i, 1]
            for direction in range(2):
                if first[u] < 0:
                    touched[vertices] = u
                    vertices += 1
                dst[arcs] = v
                nxt[arcs] = first[u]
                first[u] = arcs
                arcs += 1
                u, v = v, u
            i = links[i]
        for j in range(vertices):
            s = touched[j]
            if parent[s] >= 0:
                continue
            parent[s] = s
            stack[0] = s
            top = 1
            while top:
                top -= 1
                u = stack[top]
                i = first[u]
                while i >= 0:
                    v = dst[i]
                    if parent[v] < 0:
                        parent[v] = u
                        stack[top] = v
                        top += 1
                    elif parent[u] != v:
                        return 2, pair // k, pair % k
                    i = nxt[i]
        for j in range(vertices):
            u = touched[j]
            first[u] = -1
            parent[u] = -1
    return 0, -1, -1


def variable_edges(item):
    m = item["m"]
    body = read(item).split(b"\n", 1)[1]
    base = np.fromstring(body, dtype=np.int32, sep=" ").reshape(-1, 2)
    ptr, adj = csr(item["base_vertices"], base, m)
    u = np.repeat(np.arange(len(ptr) - 1, dtype=np.int32), np.diff(ptr))
    return np.ascontiguousarray(np.column_stack((u, adj))[u < adj])


def trace(counts, steps, n, m, arm):
    """Check the order, seed, target, stop point and variable color counts."""
    scale = m if arm == "P" else 1
    vertices = n // scale
    s = 30000 + 1000 * counts["batch"]

    def require(condition):
        if not condition:
            raise ValueError("Inconsistent attempt log or stage counts")

    require(isinstance(steps, list) and len(steps) >= 6)
    for row in steps:
        require(
            isinstance(row, list)
            and len(row) == 7
            and all(type(row[j]) is int for j in [1, 2, 4, 5, 6])
        )
    for t in range(6):
        stage, k, seed, rule, ok, length, q = steps[t]
        require(
            (stage, k, seed, rule, ok, length)
            == ("init", 0, s + t // 2, ("ID", "SL")[t % 2], 1, vertices)
        )
        require(0 < q <= vertices)
    best = min(row[-1] for row in steps[:6])
    require(best * scale == counts["initial"])
    t = 6
    while best > 1:
        for i in range(100):
            require(t < len(steps))
            stage, k, seed, rule, ok, length, q = steps[t]
            require(
                (stage, k, seed, rule)
                == ("compression", best - 1, s + 100 + i % 50, ("SL", "ID")[i // 50])
            )
            require(
                0 <= q <= k
                and (
                    (ok == 1 and length == vertices and q > 0)
                    or (ok == 0 and 0 <= length < vertices)
                )
            )
            t += 1
            if ok:
                best = q
                break
        else:
            break
    require(t == len(steps) and best * scale == counts["final"])


def count(color, n, m, arm, edges):
    if color.shape != (n,) or not np.issubdtype(color.dtype, np.integer):
        raise ValueError("Wrong shape or noninteger labels")
    unique = np.unique(color)
    k = len(unique)
    if not np.array_equal(unique, np.arange(k)):
        raise ValueError("Expected consecutive labels from zero")
    if arm == "P":
        blocks = color.reshape(-1, m)
        if (
            k % m
            or np.any(blocks[:, 0] % m)
            or not np.array_equal(blocks, blocks[:, 0, None] + np.arange(m))
        ):
            raise ValueError("Invalid Lift for P")
    # The palette sizes in this experiment are small. Avoid large pair tables
    # for malformed data and do not use their declared count to size memory.
    if k > 4096:
        raise ValueError(
            "Color count exceeds the supported range of the study verifier"
        )
    code, x, y = check_pairs(n, edges, np.ascontiguousarray(color, dtype=np.int32), k)
    if code == 1:
        raise ValueError(f"Adjacent vertices {x} and {y} have the same label")
    if code == 2:
        raise ValueError(f"Cycle on colors {x} and {y}")
    return k
