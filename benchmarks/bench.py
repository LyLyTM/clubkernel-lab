"""Benchmarks for clubkernel-lab: 8 tables, exact small-graph simulation.

Run: python3 -m benchmarks.bench
"""

import random
import time
from collections import Counter
from fractions import Fraction

from clubkernel.core import (
    adjacency, bad_pairs, bridge_k2t_c5, bridge_star_cycle6,
    bridge_star_path, cap_leaves, cap_leaves_conditional, cap_twins,
    complete_bipartite, cycle_graph, girth, greedy_ball, greedy_grow,
    grid_graph, heawood_graph, is_star, is_two_club, min_deletions_branch,
    min_deletions_dp, packing_lower_bound, path_graph, petersen_graph,
    random_graph, random_tree, reduced_core, star_graph, windmill_graph,
)


def fmt(fr):
    return f"{float(fr):.4f}"


def table1_census():
    print("== Table 1: census of all graphs on n=6, k* by girth ==")
    n = 6
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    cnt = Counter()
    for bits in range(1 << len(pairs)):
        edges = [pairs[i] for i in range(len(pairs)) if bits >> i & 1]
        cnt[(girth(n, edges), min_deletions_dp(n, edges))] += 1
    for g in [3, 4, 5, 6, None]:
        total = sum(c for (gg, _), c in cnt.items() if gg == g)
        dist = {k: cnt[(g, k)] for k in sorted(k for gg, k in cnt if gg == g)}
        mean = Fraction(sum(k * c for k, c in dist.items()), total)
        print(f"girth={g} total={total} k-dist={dist} "
              f"E[k*]={fmt(mean)} P(k*=0)={fmt(Fraction(dist.get(0, 0), total))}")


def table2_cluster_structure():
    print("\n== Table 2: what a 2-club cluster can look like, by girth ==")
    n = 6
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    cnt = Counter()
    for bits in range(1 << len(pairs)):
        edges = [pairs[i] for i in range(len(pairs)) if bits >> i & 1]
        if is_two_club(adjacency(n, edges), (1 << n) - 1):
            cnt[(girth(n, edges), is_star(n, edges))] += 1
    print("census n=6 connected diameter<=2 graphs (girth, is_star):",
          sorted(cnt.items(), key=lambda x: str(x[0])))
    print("Moore-type size bounds vs examples (Delta = max degree):")
    examples = [
        ("star K1,9 (girth inf)", star_graph(9)),
        ("C5 (girth 5)", cycle_graph(5)),
        ("Petersen (girth 5)", petersen_graph()),
        ("K_{3,3} (girth 4)", complete_bipartite(3, 3)),
        ("K_{2,8} (girth 4)", complete_bipartite(2, 8)),
        ("windmill 4 triangles (girth 3)", windmill_graph(4)),
    ]
    for name, (n, edges) in examples:
        deg = [0] * n
        for u, v in edges:
            deg[u] += 1
            deg[v] += 1
        delta = max(deg)
        print(f"{name}: n={n} Delta={delta} girth={girth(n, edges)} "
              f"Delta+1={delta + 1} Delta^2+1={delta * delta + 1} "
              f"2-club={is_two_club(adjacency(n, edges), (1 << n) - 1)}")


def table3_families():
    print("\n== Table 3: exact k* on named families ==")
    fams = [
        ("P12", path_graph(12)), ("P30", path_graph(30)),
        ("C12", cycle_graph(12)), ("C30", cycle_graph(30)),
        ("grid 3x4", grid_graph(3, 4)), ("grid 4x4", grid_graph(4, 4)),
        ("grid 4x5", grid_graph(4, 5)),
        ("K_{2,8}", complete_bipartite(2, 8)),
        ("K_{3,5}", complete_bipartite(3, 5)),
        ("Petersen", petersen_graph()), ("Heawood", heawood_graph()),
        ("windmill 6", windmill_graph(6)),
    ]
    for name, (n, edges) in fams:
        k, states = min_deletions_branch(n, edges)
        ratio = f"{n / k:.2f}" if k else "-"
        print(f"{name}: n={n} m={len(edges)} girth={girth(n, edges)} "
              f"k*={k} n/k*={ratio} m/k*={len(edges) / k:.2f}" if k else
              f"{name}: n={n} m={len(edges)} girth={girth(n, edges)} k*=0")


def table4_bridge_mass():
    print("\n== Table 4: bridge-attached good mass: n/k* unbounded raw, "
          "bounded after reduction ==")
    for name, fam, ts in [
        ("star+path (girth inf)", bridge_star_path, [1, 3, 6, 10, 20]),
        ("star+C6 (girth 6)", bridge_star_cycle6, [1, 3, 6, 9, 18]),
        ("K2t+C5 (girth 4, induced C5)", bridge_k2t_c5, [2, 4, 7, 14]),
    ]:
        for t in ts:
            n, edges = fam(t)
            k, _ = min_deletions_branch(n, edges)
            cn, cedges = reduced_core(n, edges)
            print(f"{name} t={t}: n={n} m={len(edges)} girth={girth(n, edges)} "
                  f"k*={k} raw n/k*={n / k:.2f} core n={cn} m={len(cedges)} "
                  f"core n/k*={cn / k:.2f} core m/k*={len(cedges) / k:.2f} "
                  f"(kernel bounds 6 / 5)")


def table5_reductions():
    print("\n== Table 5: reduction-rule soundness (does k* survive?) ==")
    n = 6
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    graphs = []
    for bits in range(1 << len(pairs)):
        edges = [pairs[i] for i in range(len(pairs)) if bits >> i & 1]
        graphs.append((edges, min_deletions_dp(n, edges)))
    for name, rule in [
        ("leaf cap 1", lambda e: cap_leaves(n, e, 1)),
        ("leaf cap 2", lambda e: cap_leaves(n, e, 2)),
        ("leaf cap conditional", lambda e: cap_leaves_conditional(n, e)),
    ]:
        changed = mism = 0
        for edges, k in graphs:
            n2, e2 = rule(edges)
            if n2 < n:
                changed += 1
                if min_deletions_dp(n2, e2) != k:
                    mism += 1
        print(f"census n=6 {name}: changed={changed} k*-mismatches={mism}")
    # planted twins, n=10
    for closed in [False, True]:
        for cap in [1, 2, 3]:
            rng = random.Random(3)
            changed = mism = 0
            for _ in range(120):
                n = 10
                _, edges = random_graph(n, 0.35, rng)
                adj = adjacency(n, edges)
                edges = [e for e in edges if 8 not in e and 9 not in e]
                for v in range(n):
                    if adj[0] >> v & 1 and v not in (8, 9):
                        edges.append((min(8, v), max(8, v)))
                        edges.append((min(9, v), max(9, v)))
                if closed:
                    edges += [(0, 8), (0, 9), (8, 9)]
                edges = sorted(set(edges))
                n2, e2 = cap_twins(n, edges, cap, closed=closed)
                if n2 < n:
                    changed += 1
                    if min_deletions_dp(n2, e2) != min_deletions_dp(n, edges):
                        mism += 1
            kind = "true-twin" if closed else "false-twin"
            print(f"planted {kind} cap {cap}: changed={changed}/120 "
                  f"k*-mismatches={mism}")


def _random_settings():
    return [(10, 0.2), (10, 0.4), (12, 0.25), (12, 0.5)]


def table6_greedy():
    print("\n== Table 6: greedy partition heuristics vs optimal k* ==")
    rng = random.Random(7)
    for n, p in _random_settings():
        ks, ball, grow = [], [], []
        for _ in range(40):
            _, edges = random_graph(n, p, rng)
            k = min_deletions_dp(n, edges)
            ks.append(k)
            if k:
                ball.append(Fraction(greedy_ball(n, edges)[0], k))
                grow.append(Fraction(greedy_grow(n, edges)[0], k))
        print(f"G({n},{p}): E[k*]={sum(ks) / len(ks):.2f} "
              f"ball ratio mean={fmt(sum(ball) / len(ball))} "
              f"max={fmt(max(ball))} grow ratio mean={fmt(sum(grow) / len(grow))} "
              f"max={fmt(max(grow))}")
    for n in [12, 16]:
        ks, ball, grow = [], [], []
        for _ in range(40):
            _, edges = random_tree(n, rng)
            k, _ = min_deletions_branch(n, edges)
            ks.append(k)
            if k:
                ball.append(Fraction(greedy_ball(n, edges)[0], k))
                grow.append(Fraction(greedy_grow(n, edges)[0], k))
        print(f"random tree n={n}: E[k*]={sum(ks) / len(ks):.2f} "
              f"ball ratio mean={fmt(sum(ball) / len(ball))} "
              f"max={fmt(max(ball))} grow ratio mean={fmt(sum(grow) / len(grow))} "
              f"max={fmt(max(grow))}")


def table7_packing_lb():
    print("\n== Table 7: bad-pair witness packing lower bound vs k* ==")
    rng = random.Random(7)
    for n, p in _random_settings():
        gaps, bps, tight = [], [], 0
        for _ in range(40):
            _, edges = random_graph(n, p, rng)
            k = min_deletions_dp(n, edges)
            lb = packing_lower_bound(n, edges)
            gaps.append(k - lb)
            bps.append(len(bad_pairs(n, edges)))
            tight += lb == k
        print(f"G({n},{p}): bad pairs mean={sum(bps) / len(bps):.1f} "
              f"gap k*-LB mean={sum(gaps) / len(gaps):.2f} max={max(gaps)} "
              f"tight={tight}/40")
    for n in [12, 16]:
        gaps, tight = [], 0
        for _ in range(40):
            _, edges = random_tree(n, rng)
            k, _ = min_deletions_branch(n, edges)
            lb = packing_lower_bound(n, edges)
            gaps.append(k - lb)
            tight += lb == k
        print(f"random tree n={n}: gap mean={sum(gaps) / len(gaps):.2f} "
              f"max={max(gaps)} tight={tight}/40")


def table8_scaling():
    print("\n== Table 8: exact solver scaling ==")
    rng = random.Random(13)
    for n in [8, 10, 12, 14]:
        times = []
        for _ in range(5):
            _, edges = random_graph(n, 0.3, rng)
            t0 = time.time()
            min_deletions_dp(n, edges)
            times.append(time.time() - t0)
        print(f"subset DP G({n},0.3): mean {sum(times) / len(times):.3f}s "
              f"(2^n={1 << n} masks)")
    for name, (n, edges) in [
        ("P30", path_graph(30)), ("C30", cycle_graph(30)),
        ("grid 4x5", grid_graph(4, 5)), ("Heawood", heawood_graph()),
        ("bridge star t=20", bridge_star_path(20)),
    ]:
        t0 = time.time()
        k, states = min_deletions_branch(n, edges)
        print(f"branch {name}: n={n} m={len(edges)} k*={k} states={states} "
              f"{time.time() - t0:.3f}s (brute force would scan 2^m="
              f"{1 << len(edges)} deletion sets)")


if __name__ == "__main__":
    start = time.time()
    table1_census()
    table2_cluster_structure()
    table3_families()
    table4_bridge_mass()
    table5_reductions()
    table6_greedy()
    table7_packing_lb()
    table8_scaling()
    print(f"\ntotal {time.time() - start:.1f}s")
