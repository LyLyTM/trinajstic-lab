"""Benchmark / census tables for trinajstic-lab (exact, seeded).

Run: python3 benchmarks/bench_trinajstic.py
"""

import itertools
import math
import random
import sys
import time
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from trinajstic_lab.core import (  # noqa: E402
    alpha_root, census, centroid_branches, critical_exponent,
    degree_sequence, diameter, diff_profile, double_broom,
    leaf_local_minima, leaf_moves, maximizers, minimizers, path,
    prufer_edges, star, star_value, subdivided_star, trinajstic,
    twin_hub, unrooted_trees, wang_counterexample_1,
    wang_counterexample_2,
)

rng = random.Random(20261222)


def table(n, title):
    print(f"\n== Table {n}: {title} ==")


def spider(arms):
    edges = []
    nxt = 1
    for length in arms:
        prev = 0
        for _ in range(length):
            edges.append((prev, nxt))
            prev = nxt
            nxt += 1
    return nxt, tuple(edges)


def main():
    t0 = time.time()

    table(1, "census: minimum / star / second value / maximum (unlabeled)")
    for n in range(3, 17):
        best, mins, rows = minimizers(n)
        vals = sorted({r[0] for r in rows})
        print(f"n={n} trees={len(rows)} min={best} star={star_value(n)} "
              f"second={vals[1] if len(vals) > 1 else '-'} max={vals[-1]} "
              f"nmin={len(mins)}")

    table(2, "minimizer shapes n=3..16")
    names = {8: "D(2,4,2)", 9: "D(2,5,2)", 10: "D(3,4,3)"}
    for n in range(3, 17):
        best, mins, _ = minimizers(n)
        e = mins[0][1]
        label = names.get(n, "path" if diameter(n, e) == n - 1 else "star")
        print(f"n={n} {label} NT={best} deg={degree_sequence(n, e)} "
              f"diam={diameter(n, e)} profile={sorted(dict(mins[0][2]).items())}")

    table(3, "critical exponent alpha_n and competitor (exact census)")
    for n in range(4, 17):
        root, e, profile, (lo, hi) = critical_exponent(n)
        print(f"n={n} alpha_n={root:.6f} bracket=[{float(lo):.6f},"
              f"{float(hi):.6f}] competitor_deg={degree_sequence(n, e)} "
              f"ratio_sqrtlog2={root / math.sqrt(math.log2(n)):.4f}")

    table(4, "integer alpha: minimizer value, star value, star rank")
    for alpha in (1, 2, 3, 4):
        for n in range(5, 15):
            best, mins, rows = minimizers(n, alpha)
            rank = 1 + sum(1 for r in rows if r[0] < star_value(n, alpha))
            print(f"alpha={alpha} n={n} min={best} star={star_value(n, alpha)} "
                  f"star_rank={rank}/{len(rows)} mindeg={degree_sequence(n, mins[0][1])}")

    table(5, "Wang counterexample 1: balanced double star, move one leaf")
    for n in range(6, 21):
        before, after = wang_counterexample_1(n)
        print(f"n={n} NT={before} NT'={after} diff={after - before}")

    table(6, "Wang counterexample 2: D(a,5,b), move all leaves one step")
    for n in range(6, 21):
        before, after = wang_counterexample_2(n)
        a = -(-(n - 5) // 2)
        formula = 6 * a * a if n % 2 == 0 else 2 * a * (2 * a - 1)
        print(f"n={n} a={a} NT={before} NT'={after} diff={after - before} "
              f"formula={formula}")

    table(7, "twin-hub D(a,b+2,a): NT - NT(star) grid")
    for a in range(1, 7):
        row = []
        for b in range(7):
            n, e = twin_hub(a, b)
            row.append(trinajstic(diff_profile(n, e)) - star_value(n))
        print(f"a={a} b=0..6 {row}")

    table(8, "families at fixed n: star/path/double-broom/subdivided star")
    for n in (10, 11, 12, 15, 20, 30):
        vals = {
            "star": star_value(n),
            "path": trinajstic(diff_profile(n, path(n))),
            "subdiv_star_L2": trinajstic(diff_profile(n, subdivided_star(n, 2))),
        }
        # best balanced double broom D(a,k,a) with a+k+a=n
        best_db = None
        for k in range(2, n - 1):
            if (n - k) % 2:
                continue
            a = (n - k) // 2
            if a < 1:
                continue
            nn, e = double_broom(a, k, a)
            v = trinajstic(diff_profile(n, e))
            if best_db is None or v < best_db[0]:
                best_db = (v, a, k)
        print(f"n={n} {vals} best_double_broom={best_db}")

    table(9, "leaf-reattachment local minima census")
    for n in range(4, 14):
        loc = leaf_local_minima(n)
        print(f"n={n} trees={len(unrooted_trees(n))} local_minima={len(loc)} "
              f"values={sorted(v for v, _, _ in loc)} star={star_value(n)}")

    table(10, "maximizers: spider with arms of length 2")
    for n in range(5, 15):
        best, maxs, _ = maximizers(n)
        arms = [2] * ((n - 1) // 2) + ([1] if (n - 1) % 2 else [])
        nn, e = spider(arms)
        print(f"n={n} max={best} nmax={len(maxs)} deg={degree_sequence(n, maxs[0][1])} "
              f"spider_arms={arms} spider_NT={trinajstic(diff_profile(n, e))}")

    table(11, "labeled census via Pruefer sequences n<=8")
    for n in range(3, 9):
        vals = Counter()
        for seq in itertools.product(range(n), repeat=n - 2):
            vals[trinajstic(diff_profile(n, prufer_edges(seq)))] += 1
        items = sorted(vals.items())
        total = sum(vals.values())
        cum = 0
        median = None
        for v, c in items:
            cum += c
            if median is None and cum >= total / 2:
                median = v
        print(f"n={n} labeled={total} min={items[0]} star_count={vals[star_value(n)]} "
              f"median={median} max={items[-1]} distinct={len(items)}")

    table(12, "centroid branches: minimizer vs alpha competitor")
    for n in range(7, 15):
        _, mins, _ = minimizers(n)
        _, e, _, _ = critical_exponent(n)
        print(f"n={n} minimizer_branches={centroid_branches(n, mins[0][1])[1]} "
              f"competitor_branches={centroid_branches(n, e)[1]}")

    table(13, "sign of min-tree gap at rational alpha (star wins iff >=0)")
    for n in (10, 11, 12):
        profiles = [dict(p) for _, p in census(n)
                    if dict(p).get(n - 2, 0) < n - 1]  # exclude star
        for alpha in (1.5, 1.9, 2.0, 2.1, 2.5):
            gap = min(
                sum(c * d ** alpha for d, c in p.items() if d > 0)
                - star_value(n, 1) * (n - 2) ** (alpha - 1)
                for p in profiles
            )
            print(f"n={n} alpha={alpha} min_gap={gap:.3f}")

    table(14, "double-broom upper bounds for alpha_n at larger n")
    for n in (20, 30, 50, 80, 120):
        best = None
        for k in range(2, n - 1):
            if (n - k) % 2:
                continue
            a = (n - k) // 2
            if a < 1:
                continue
            nn, e = double_broom(a, k, a)
            root = alpha_root(diff_profile(n, e), n)
            if root and (best is None or root < best[0]):
                best = (root, a, k)
        print(f"n={n} alpha_n<={best[0]:.4f} at D({best[1]},{best[2]},{best[1]}) "
              f"sqrt(log2 n)={math.sqrt(math.log2(n)):.4f} "
              f"ratio={best[0] / math.sqrt(math.log2(n)):.4f}")

    table(15, "leaf-move descent from random labeled trees (seeded)")
    for n in (12, 16, 20):
        ends = Counter()
        steps = []
        for _ in range(100):
            e = prufer_edges(tuple(rng.randrange(n) for _ in range(n - 2)))
            v = trinajstic(diff_profile(n, e))
            s = 0
            while True:
                moves = list(leaf_moves(n, e))
                rng.shuffle(moves)
                improved = False
                for _, _, ne in moves:
                    nv = trinajstic(diff_profile(n, ne))
                    if nv < v:
                        e, v = ne, nv
                        s += 1
                        improved = True
                        break
                if not improved:
                    break
            ends[v] += 1
            steps.append(s)
        print(f"n={n} star={star_value(n)} end_values={sorted(ends.items())} "
              f"mean_steps={sum(steps) / len(steps):.2f} "
              f"reached_star={ends.get(star_value(n), 0)}/100")

    print(f"\ntotal {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
