"""Exact small-graph simulation of 2-Club Cluster Edge Deletion.

Reconstruction from the abstract of arXiv:2612.35164 (abstract only):
delete at most k edges so every connected component has diameter <= 2.
The paper studies kernel size as a function of girth.  Here everything is
computed exactly on small graphs with the standard library only.

Key reformulation used throughout: an optimal deletion set can be taken
to be exactly the set of edges between the final components, so

    k* = min over partitions of V into induced diameter-<=2 connected
         clusters of (number of edges with ends in different clusters)
       = m - max over such partitions of (internal edges).

Deleting an intra-component edge is never useful: it can only increase
distances, and splitting a component is the same as a finer partition.
"""

from collections import deque
from functools import lru_cache
from itertools import combinations


# ---------------------------------------------------------------- graphs

def adjacency(n, edges):
    """Adjacency as a list of bitmasks."""
    adj = [0] * n
    for u, v in edges:
        adj[u] |= 1 << v
        adj[v] |= 1 << u
    return adj


def girth(n, edges):
    """Length of the shortest cycle, or None for a forest."""
    adj = adjacency(n, edges)
    best = None
    for s in range(n):
        dist = {s: 0}
        parent = {s: -1}
        queue = deque([s])
        while queue:
            u = queue.popleft()
            nbrs = adj[u]
            while nbrs:
                bit = nbrs & -nbrs
                v = bit.bit_length() - 1
                nbrs -= bit
                if v not in dist:
                    dist[v] = dist[u] + 1
                    parent[v] = u
                    queue.append(v)
                elif parent[u] != v and parent[v] != u:
                    cyc = dist[u] + dist[v] + 1
                    if best is None or cyc < best:
                        best = cyc
    return best


def components(n, edges):
    adj = adjacency(n, edges)
    seen = [False] * n
    comps = []
    for s in range(n):
        if seen[s]:
            continue
        comp = []
        stack = [s]
        seen[s] = True
        while stack:
            u = stack.pop()
            comp.append(u)
            nbrs = adj[u]
            while nbrs:
                bit = nbrs & -nbrs
                v = bit.bit_length() - 1
                nbrs -= bit
                if not seen[v]:
                    seen[v] = True
                    stack.append(v)
        comps.append(sorted(comp))
    return comps


def is_two_club(adj, mask):
    """True iff the induced subgraph on mask is connected, diameter <= 2."""
    if mask == 0:
        return False
    if mask & (mask - 1) == 0:
        return True
    # connectivity by bitmask BFS
    seed = mask & -mask
    reached = seed
    frontier = seed
    while frontier:
        nxt = 0
        f = frontier
        while f:
            bit = f & -f
            u = bit.bit_length() - 1
            f -= bit
            nxt |= adj[u]
        nxt &= mask & ~reached
        reached |= nxt
        frontier = nxt
    if reached != mask:
        return False
    # diameter <= 2: two-step closure of every vertex covers mask
    m = mask
    while m:
        bit = m & -m
        u = bit.bit_length() - 1
        m -= bit
        step1 = adj[u] & mask
        cover = step1 | bit
        s = step1
        while s:
            b2 = s & -s
            w = b2.bit_length() - 1
            s -= b2
            cover |= adj[w] & mask
        if cover != mask:
            return False
    return True


def is_star(n, edges):
    if n <= 2:
        return True
    deg = [0] * n
    for u, v in edges:
        deg[u] += 1
        deg[v] += 1
    return len(edges) == n - 1 and max(deg) == n - 1


# ---------------------------------------------------------------- solvers

def _internal_edges(adj, mask):
    total = 0
    m = mask
    while m:
        bit = m & -m
        u = bit.bit_length() - 1
        m -= bit
        total += bin(adj[u] & m).count("1")
    return total


def min_deletions_dp(n, edges):
    """Exact k* by subset DP over valid clusters.  Practical for n <= 15."""
    adj = adjacency(n, edges)
    size = 1 << n
    valid = [False] * size
    internal = [0] * size
    for mask in range(1, size):
        valid[mask] = is_two_club(adj, mask)
        bit = mask & -mask
        u = bit.bit_length() - 1
        rest = mask ^ bit
        internal[mask] = internal[rest] + bin(adj[u] & rest).count("1")
    neg = -10 ** 9
    dp = [neg] * size
    dp[0] = 0
    for mask in range(size):
        if dp[mask] == neg:
            continue
        rem = (size - 1) ^ mask
        if not rem:
            continue
        vbit = rem & -rem
        sub = rem
        while sub:
            if sub & vbit and valid[sub]:
                nmask = mask | sub
                val = dp[mask] + internal[sub]
                if val > dp[nmask]:
                    dp[nmask] = val
            sub = (sub - 1) & rem
    return len(edges) - dp[size - 1]


def min_deletions_branch(n, edges):
    """Exact k* by memoised branching on the cluster of one vertex.

    A cluster containing v only uses vertices within distance 2 of v.
    Clusters are generated include-first with branch-and-bound: an edge
    between the partial cluster and an excluded vertex is a forced cut,
    so internal(rem) - forced_cut bounds every completion.  Branching
    vertex = smallest distance-<=2 candidate set.  Sparse/star-like
    graphs stay fast far beyond the subset-DP range.
    Returns (k, number_of_states).
    """
    adj = adjacency(n, edges)
    states = [0]

    def candidate_mask(rem, v):
        cand = rem & ((1 << v) | adj[v])
        nbrs = adj[v] & rem
        while nbrs:
            bit = nbrs & -nbrs
            u = bit.bit_length() - 1
            nbrs -= bit
            cand |= adj[u] & rem
        return cand

    @lru_cache(maxsize=None)
    def dp(rem):
        if rem == 0:
            return 0
        states[0] += 1
        v, cand, best_size = None, None, None
        m = rem
        while m:
            bit = m & -m
            u = bit.bit_length() - 1
            m -= bit
            c = candidate_mask(rem, u)
            size = bin(c).count("1")
            if best_size is None or size < best_size:
                v, cand, best_size = u, c, size
                if size <= 2:
                    break
        others = [u for u in range(n) if cand >> u & 1 and u != v]
        others.sort(key=lambda u: -bin(adj[u] & rem).count("1"))
        total_internal = _internal_edges(adj, rem)
        best = [-10 ** 9]

        def generate(i, cluster, excluded, forced_cut):
            if total_internal - forced_cut <= best[0]:
                return
            if i == len(others):
                if is_two_club(adj, cluster):
                    val = _internal_edges(adj, cluster) + dp(rem & ~cluster)
                    if val > best[0]:
                        best[0] = val
                return
            u = others[i]
            # include u: edges u-excluded become forced cuts
            generate(i + 1, cluster | (1 << u), excluded,
                     forced_cut + bin(adj[u] & excluded).count("1"))
            # exclude u: edges u-cluster become forced cuts
            generate(i + 1, cluster, excluded | (1 << u),
                     forced_cut + bin(adj[u] & cluster).count("1"))

        generate(0, 1 << v, 0, 0)
        return best[0]

    return len(edges) - dp((1 << n) - 1), states[0]


def brute_min_deletions(n, edges):
    """Exact k* by enumerating deletion sets (verification oracle)."""
    m = len(edges)
    for k in range(m + 1):
        for deleted in combinations(range(m), k):
            rest = [e for i, e in enumerate(edges) if i not in deleted]
            adj = adjacency(n, rest)
            ok = True
            for comp in components(n, rest):
                mask = sum(1 << v for v in comp)
                if not is_two_club(adj, mask):
                    ok = False
                    break
            if ok:
                return k
    return m


# ------------------------------------------------------- bad pairs / bounds

def distances(n, edges, source):
    adj = adjacency(n, edges)
    dist = {source: 0}
    queue = deque([source])
    while queue:
        u = queue.popleft()
        nbrs = adj[u]
        while nbrs:
            bit = nbrs & -nbrs
            v = bit.bit_length() - 1
            nbrs -= bit
            if v not in dist:
                dist[v] = dist[u] + 1
                queue.append(v)
    return dist


def bad_pairs(n, edges):
    """Pairs at distance >= 3: deletion cannot create a common neighbour
    or an edge, so every bad pair must end up in different components."""
    out = []
    for i in range(n):
        dist = distances(n, edges, i)
        for j in range(i + 1, n):
            if dist.get(j, 0) >= 3:
                out.append((i, j, dist[j]))
    return out


def _witness_path(n, edges, s, t):
    adj = adjacency(n, edges)
    parent = {s: -1}
    queue = deque([s])
    while queue:
        u = queue.popleft()
        if u == t:
            break
        nbrs = adj[u]
        while nbrs:
            bit = nbrs & -nbrs
            v = bit.bit_length() - 1
            nbrs -= bit
            if v not in parent:
                parent[v] = u
                queue.append(v)
    path = []
    u = t
    while parent[u] != -1:
        path.append(tuple(sorted((u, parent[u]))))
        u = parent[u]
    return path


def packing_lower_bound(n, edges):
    """Greedy packing of edge-disjoint witness paths of bad pairs.

    The deletion set must intersect every s-t path of a bad pair (s, t)
    (otherwise s, t stay connected, non-adjacent, with no common
    neighbour), in particular the witness path; edge-disjoint witnesses
    therefore need distinct deletions.
    """
    used = set()
    count = 0
    for s, t, _ in sorted(bad_pairs(n, edges), key=lambda x: x[2]):
        path = _witness_path(n, edges, s, t)
        if any(e in used for e in path):
            continue
        used.update(path)
        count += 1
    return count


# ---------------------------------------------------------------- greedy

def _partition_cost(edges, clusters):
    owner = {}
    for idx, cluster in enumerate(clusters):
        for v in cluster:
            owner[v] = idx
    return sum(1 for u, v in edges if owner[u] != owner[v])


def greedy_ball(n, edges):
    """Repeatedly take the closed neighbourhood of a max-degree vertex."""
    adj = adjacency(n, edges)
    rem = set(range(n))
    clusters = []
    while rem:
        rem_mask = sum(1 << v for v in rem)
        v = max(rem, key=lambda x: bin(adj[x] & rem_mask).count("1"))
        cluster = {v} | {u for u in rem if adj[v] >> u & 1}
        clusters.append(cluster)
        rem -= cluster
    return _partition_cost(edges, clusters), clusters


def greedy_grow(n, edges):
    """Seed at a max-degree vertex, greedily add the vertex with the
    largest internal-edge gain that keeps the cluster a 2-club."""
    adj = adjacency(n, edges)
    rem = set(range(n))
    clusters = []
    while rem:
        v = max(rem, key=lambda x: sum(1 for y in rem if adj[x] >> y & 1))
        cluster = {v}
        while True:
            best, best_gain = None, 0
            for u in rem - cluster:
                mask = sum(1 << y for y in cluster | {u})
                if not is_two_club(adj, mask):
                    continue
                gain = sum(1 for w in cluster if adj[u] >> w & 1)
                if gain > best_gain:
                    best, best_gain = u, gain
            if best is None:
                break
            cluster.add(best)
        clusters.append(cluster)
        rem -= cluster
    return _partition_cost(edges, clusters), clusters


# ------------------------------------------------------------- reductions

def _relabel(n, edges, keep):
    keep = sorted(keep)
    idx = {v: i for i, v in enumerate(keep)}
    return len(keep), [(idx[u], idx[v]) for u, v in edges
                        if u in idx and v in idx]


def remove_good_components(n, edges):
    """Drop components that are already 2-clubs (they cost 0 deletions
    and never interact with the rest)."""
    adj = adjacency(n, edges)
    keep = []
    for comp in components(n, edges):
        mask = sum(1 << v for v in comp)
        if not is_two_club(adj, mask):
            keep.extend(comp)
    return _relabel(n, edges, keep)


def _degrees(n, edges):
    deg = [0] * n
    nbrs = [[] for _ in range(n)]
    for u, v in edges:
        deg[u] += 1
        deg[v] += 1
        nbrs[u].append(v)
        nbrs[v].append(u)
    return deg, nbrs


def cap_leaves(n, edges, cap):
    """Keep at most `cap` leaves per neighbour, delete the rest."""
    deg, nbrs = _degrees(n, edges)
    remove = set()
    for u in range(n):
        leaves = [v for v in nbrs[u] if deg[v] == 1]
        remove.update(leaves[cap:])
    return _relabel(n, edges, [v for v in range(n) if v not in remove])


def cap_leaves_conditional(n, edges):
    """Cap leaves at 1 when the neighbour has at most one non-leaf
    neighbour, else at 2.  (Cap 1 unconditionally is unsound; see tests.)"""
    deg, nbrs = _degrees(n, edges)
    remove = set()
    for u in range(n):
        leaves = [v for v in nbrs[u] if deg[v] == 1]
        non_leaf = [v for v in nbrs[u] if deg[v] > 1]
        cap = 1 if len(non_leaf) <= 1 else 2
        remove.update(leaves[cap:])
    return _relabel(n, edges, [v for v in range(n) if v not in remove])


def cap_twins(n, edges, cap, closed=False):
    """Keep at most `cap` vertices per twin class (same open neighbourhood,
    or same closed neighbourhood when closed=True)."""
    adj = adjacency(n, edges)
    groups = {}
    for v in range(n):
        key = adj[v] | (1 << v) if closed else adj[v]
        if key:
            groups.setdefault(key, []).append(v)
    remove = set()
    for vs in groups.values():
        remove.update(vs[cap:])
    return _relabel(n, edges, [v for v in range(n) if v not in remove])


def reduced_core(n, edges):
    """Good-component removal + conditional leaf cap, iterated."""
    n, edges = remove_good_components(n, edges)
    while True:
        n2, edges2 = cap_leaves_conditional(n, edges)
        n2, edges2 = remove_good_components(n2, edges2)
        if n2 == n:
            return n, edges
        n, edges = n2, edges2


# ---------------------------------------------------------------- families

def path_graph(n):
    return n, [(i, i + 1) for i in range(n - 1)]


def cycle_graph(n):
    return n, [(i, (i + 1) % n) for i in range(n)]


def star_graph(t):
    return t + 1, [(0, i) for i in range(1, t + 1)]


def complete_bipartite(a, b):
    return a + b, [(i, a + j) for i in range(a) for j in range(b)]


def grid_graph(rows, cols):
    edges = []
    for i in range(rows):
        for j in range(cols):
            if i + 1 < rows:
                edges.append((i * cols + j, (i + 1) * cols + j))
            if j + 1 < cols:
                edges.append((i * cols + j, i * cols + j + 1))
    return rows * cols, edges


def petersen_graph():
    edges = [(i, (i + 1) % 5) for i in range(5)]
    edges += [(i, i + 5) for i in range(5)]
    edges += [(5 + i, 5 + (i + 2) % 5) for i in range(5)]
    return 10, edges


def heawood_graph():
    edges = [(i, (i + 1) % 14) for i in range(14)]
    edges += [(i, (i + 5) % 14) for i in range(0, 14, 2)]
    return 14, edges


def windmill_graph(t):
    """t triangles sharing one vertex (girth 3, diameter 2)."""
    edges = []
    for i in range(t):
        a, b = 1 + 2 * i, 2 + 2 * i
        edges += [(0, a), (0, b), (a, b)]
    return 1 + 2 * t, edges


def bridge_star_path(t):
    """Star with t leaves, bridge to a P4 gadget: girth inf, k* = 1,
    n arbitrary -- raw n/k is unbounded without reduction rules."""
    edges = [(0, i) for i in range(1, t + 1)]
    edges += [(0, t + 1), (t + 1, t + 2), (t + 2, t + 3), (t + 3, t + 4)]
    return t + 5, edges


def bridge_star_cycle6(t):
    """Star with t leaves, bridge to C6: girth 6, k* = 3, n arbitrary."""
    edges = [(0, i) for i in range(1, t + 1)]
    edges += [(0, t + 1)]
    edges += [(t + 1 + i, t + 1 + (i + 1) % 6) for i in range(6)]
    return t + 7, edges


def bridge_k2t_c5(t):
    """K_{2,t} (girth 4), bridge to a C5 with a pendant P2: contains an
    induced C5, k* = 2, n arbitrary."""
    edges = [(0, 2 + i) for i in range(t)] + [(1, 2 + i) for i in range(t)]
    x = t + 2
    edges += [(0, x)]
    edges += [(x + i, x + (i + 1) % 5) for i in range(5)]
    edges += [(x + 2, x + 5), (x + 5, x + 6)]
    return x + 7, edges


def random_graph(n, p, rng):
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    return n, [e for e in pairs if rng.random() < p]


def random_tree(n, rng):
    return n, [(rng.randrange(i), i) for i in range(1, n)]
