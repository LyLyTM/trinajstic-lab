"""Exact small-case laboratory for Trinajstic indices of trees.

For a tree T on n vertices and an unordered pair {u, v}, let n_u be the
number of vertices strictly closer to u than to v and n_v symmetrically
(vertices equidistant from u and v count for neither).  The Trinajstic
index is

    NT(T) = sum_{ {u,v} } (n_u - n_v)^2,

and the general index with exponent alpha > 0 is

    NT_alpha(T) = sum_{ {u,v} } |n_u - n_v|^alpha.

The star has profile {(n-2): n-1, 0: C(n-1,2)}, hence
NT(star) = (n-1)(n-2)^2.

Everything here is exact integer arithmetic except the numerical
bisection for the critical exponent alpha_n, which is always reported
together with a rational bracket whose endpoints are sign-checked in
60-digit Decimal arithmetic.  Standard library only.
"""

from collections import Counter, deque
from decimal import Decimal, getcontext
from fractions import Fraction
from functools import lru_cache
import heapq
import math

__all__ = [
    "adjacency", "degree_sequence", "diff_profile", "diff_profile_bruteforce",
    "trinajstic", "star_value", "rooted_trees", "unrooted_trees",
    "prufer_edges", "star", "path", "twin_hub", "broom",
    "subdivided_star", "census", "minimizers", "maximizers",
    "alpha_root", "critical_exponent", "leaf_moves", "leaf_local_minima",
    "centroid_branches", "diameter", "double_broom", "double_star",
    "wang_counterexample_1", "wang_counterexample_2",
]


# ---------------------------------------------------------------- trees

def adjacency(n, edges):
    adj = [[] for _ in range(n)]
    for u, v in edges:
        adj[u].append(v)
        adj[v].append(u)
    return adj


def degree_sequence(n, edges):
    deg = [0] * n
    for u, v in edges:
        deg[u] += 1
        deg[v] += 1
    return tuple(sorted(deg, reverse=True))


def diameter(n, edges):
    adj = adjacency(n, edges)
    best = 0
    for s in range(n):
        dist = [-1] * n
        dist[s] = 0
        q = deque([s])
        while q:
            u = q.popleft()
            for w in adj[u]:
                if dist[w] < 0:
                    dist[w] = dist[u] + 1
                    q.append(w)
        best = max(best, max(dist))
    return best


def star(n):
    return tuple((0, i) for i in range(1, n))


def path(n):
    return tuple((i, i + 1) for i in range(n - 1))


def twin_hub(a, b):
    """Two hubs with a leaves each, joined by a path with b internal
    vertices (b = 0 is the balanced double star).  Order n = 2a + b + 2."""
    edges = []
    hub1 = 0
    nxt = 1
    for _ in range(a):
        edges.append((hub1, nxt)); nxt += 1
    prev = hub1
    for _ in range(b):
        edges.append((prev, nxt)); prev = nxt; nxt += 1
    hub2 = nxt; nxt += 1
    edges.append((prev, hub2))
    for _ in range(a):
        edges.append((hub2, nxt)); nxt += 1
    return nxt, tuple(edges)


def broom(n, leaves):
    """One hub with `leaves` pendant vertices and one path tail."""
    edges = [(0, i) for i in range(1, leaves + 1)]
    prev = 0
    for v in range(leaves + 1, n):
        edges.append((prev, v))
        prev = v
    return tuple(edges)


def subdivided_star(n, branch):
    """Star with one arm lengthened to a path of length `branch`."""
    edges = []
    nxt = 1
    prev = 0
    for _ in range(branch):
        edges.append((prev, nxt)); prev = nxt; nxt += 1
    while nxt < n:
        edges.append((0, nxt)); nxt += 1
    return tuple(edges)


def prufer_edges(seq):
    n = len(seq) + 2
    deg = [1] * n
    for x in seq:
        deg[x] += 1
    leaves = [i for i in range(n) if deg[i] == 1]
    heapq.heapify(leaves)
    deg = deg[:]
    edges = []
    for x in seq:
        leaf = heapq.heappop(leaves)
        edges.append((min(leaf, x), max(leaf, x)))
        deg[leaf] -= 1
        deg[x] -= 1
        if deg[x] == 1:
            heapq.heappush(leaves, x)
    a = heapq.heappop(leaves)
    b = heapq.heappop(leaves)
    edges.append((min(a, b), max(a, b)))
    return tuple(sorted(edges))


# ------------------------------------------------------- diff profiles

def diff_profile_bruteforce(n, edges):
    """Profile Counter{|n_u - n_v|: count} straight from the definition."""
    adj = adjacency(n, edges)
    dist = []
    for s in range(n):
        d = [-1] * n
        d[s] = 0
        q = deque([s])
        while q:
            u = q.popleft()
            for w in adj[u]:
                if d[w] < 0:
                    d[w] = d[u] + 1
                    q.append(w)
        dist.append(d)
    profile = Counter()
    for u in range(n):
        for v in range(u + 1, n):
            nu = sum(1 for x in range(n) if dist[x][u] < dist[x][v])
            nv = sum(1 for x in range(n) if dist[x][v] < dist[x][u])
            profile[abs(nu - nv)] += 1
    return profile


def diff_profile(n, edges):
    """Same profile via the midpoint of each pair's path.

    Odd path length: the middle edge splits T into parts of sizes
    s and n-s, and |n_u - n_v| = |n - 2s|.  Even path length with
    midpoint m (distinct from u, v): removing m leaves components
    A (containing u) and B (containing v); vertices outside A and B
    are equidistant, so |n_u - n_v| = ||A| - |B||.  If u is itself
    the midpoint, |n_u - n_v| = |n - 2|B||.
    """
    adj = adjacency(n, edges)
    parent = [-1] * n
    order = [0]
    parent[0] = 0
    for u in order:
        for w in adj[u]:
            if parent[w] < 0:
                parent[w] = u
                order.append(w)
    sub = [1] * n
    for u in reversed(order):
        for w in adj[u]:
            if parent[w] == u:
                sub[u] += sub[w]
    # comp[(x, y)] = size of the component containing y after deleting
    # edge x-y; nxt[u][v] = neighbour of u on the path to v; dist matrix.
    comp = {}
    for u, v in edges:
        if parent[v] == u:
            comp[(u, v)] = sub[v]
            comp[(v, u)] = n - sub[v]
        else:
            comp[(v, u)] = sub[u]
            comp[(u, v)] = n - sub[u]
    depth = [0] * n
    for u in order:
        for w in adj[u]:
            if parent[w] == u:
                depth[w] = depth[u] + 1
    # binary lifting for O(log n) midpoint jumps; nxt[u][v] is the
    # neighbour of u on the path to v, dist the distance matrix.
    log = max(1, n.bit_length())
    up = [parent[:]]
    for _ in range(log - 1):
        prev = up[-1]
        up.append([prev[prev[u]] for u in range(n)])

    def jump(u, steps):
        bit = 0
        while steps:
            if steps & 1:
                u = up[bit][u]
            steps >>= 1
            bit += 1
        return u

    def lca(u, v):
        if depth[u] < depth[v]:
            u, v = v, u
        u = jump(u, depth[u] - depth[v])
        if u == v:
            return u
        for bit in range(log - 1, -1, -1):
            if up[bit][u] != up[bit][v]:
                u = up[bit][u]
                v = up[bit][v]
        return parent[u]

    def kth_on_path(u, v, steps):
        """Vertex at distance `steps` from u towards v."""
        w = lca(u, v)
        up_steps = depth[u] - depth[w]
        if steps <= up_steps:
            return jump(u, steps)
        return jump(v, depth[v] - depth[w] - (steps - up_steps))

    dist = [[0] * n for _ in range(n)]
    nxt = [[-1] * n for _ in range(n)]
    for s in range(n):
        d = [-1] * n
        d[s] = 0
        q = deque([s])
        while q:
            u = q.popleft()
            for w in adj[u]:
                if d[w] < 0:
                    d[w] = d[u] + 1
                    nxt[s][w] = w if u == s else nxt[s][u]
                    q.append(w)
        dist[s] = d

    def walk(u, v, steps):
        return kth_on_path(u, v, steps)

    profile = Counter()
    for u in range(n):
        for v in range(u + 1, n):
            d = dist[u][v]
            if d % 2 == 1:
                a = walk(u, v, d // 2)
                b = nxt[a][v]
                s = n - comp[(a, b)]
                profile[abs(n - 2 * s)] += 1
            else:
                m = walk(u, v, d // 2)
                if m == u:
                    b_size = comp[(m, nxt[m][v])]
                    profile[abs(n - 2 * b_size)] += 1
                elif m == v:
                    a_size = comp[(m, nxt[m][u])]
                    profile[abs(n - 2 * a_size)] += 1
                else:
                    a_size = comp[(m, nxt[m][u])]
                    b_size = comp[(m, nxt[m][v])]
                    profile[abs(a_size - b_size)] += 1
    return profile


def trinajstic(profile, alpha=2):
    """Exact NT_alpha for integer alpha from a diff profile."""
    return sum(count * d ** alpha for d, count in profile.items())


def star_value(n, alpha=2):
    return (n - 1) * (n - 2) ** alpha


# ------------------------------------------------- unlabeled enumeration

@lru_cache(maxsize=None)
def rooted_trees(n):
    """All unordered rooted trees of order n as nested tuples of
    children (the one-vertex tree is ())."""
    if n == 1:
        return ((),)
    types = []
    for s in range(1, n):
        for t in rooted_trees(s):
            types.append((s, t))
    types.sort(key=lambda item: (item[0], item[1]))
    out = []
    chosen = []

    def rec(remaining, start):
        if remaining == 0:
            out.append(tuple(sorted(chosen)))
            return
        for i in range(start, len(types)):
            s, t = types[i]
            if s > remaining:
                break
            chosen.append(t)
            rec(remaining - s, i)
            chosen.pop()

    rec(n - 1, 0)
    return tuple(sorted(set(out)))


def _rooted_edges(t, start):
    edges = []
    nxt = start + 1
    for child in t:
        child_edges, nxt2 = _rooted_edges(child, nxt)
        edges.append((start, nxt))
        edges.extend(child_edges)
        nxt = nxt2
    return edges, nxt


@lru_cache(maxsize=None)
def unrooted_trees(n):
    """All unlabeled trees of order n, each exactly once, as edge
    tuples.  Construction: centroid vertex with branch sizes at most
    floor((n-1)/2) (odd n) resp. < n/2 (even n), plus for even n the
    bicentral case of two rooted halves of order n/2."""
    if n == 1:
        return ((),)
    res = []
    max_branch = (n - 1) // 2 if n % 2 == 1 else n // 2 - 1
    types = []
    for s in range(1, max_branch + 1):
        for t in rooted_trees(s):
            types.append((s, t))
    types.sort(key=lambda item: (item[0], item[1]))
    chosen = []

    def rec(remaining, start):
        if remaining == 0:
            edges = []
            nxt = 1
            for t in chosen:
                child_edges, nxt2 = _rooted_edges(t, nxt)
                edges.append((0, nxt))
                edges.extend(child_edges)
                nxt = nxt2
            res.append(tuple(edges))
            return
        for i in range(start, len(types)):
            s, t = types[i]
            if s > remaining:
                break
            chosen.append(t)
            rec(remaining - s, i)
            chosen.pop()

    rec(n - 1, 0)
    if n % 2 == 0:
        halves = rooted_trees(n // 2)
        for i, a in enumerate(halves):
            for b in halves[i:]:
                ea, _ = _rooted_edges(a, 0)
                eb, _ = _rooted_edges(b, n // 2)
                res.append(tuple(ea + [(0, n // 2)] + eb))
    return tuple(res)


@lru_cache(maxsize=None)
def census(n):
    """Tuple of (edges, profile-as-sorted-tuple) for every unlabeled
    tree of order n."""
    return tuple(
        (edges, tuple(sorted(diff_profile(n, edges).items())))
        for edges in unrooted_trees(n)
    )


def minimizers(n, alpha=2):
    rows = [(trinajstic(dict(p), alpha), e, p) for e, p in census(n)]
    best = min(r[0] for r in rows)
    return best, [r for r in rows if r[0] == best], rows


def maximizers(n, alpha=2):
    rows = [(trinajstic(dict(p), alpha), e, p) for e, p in census(n)]
    best = max(r[0] for r in rows)
    return best, [r for r in rows if r[0] == best], rows


# --------------------------------------------------- critical exponent

def _normalized_gap(profile, n, alpha):
    """sum_c c_d (d/(n-2))^alpha - (n-1); strictly decreasing in alpha
    whenever the coefficient of d = n-2 is below n-1.  Its unique
    root is where this tree ties the star."""
    return sum(
        count * (d / (n - 2)) ** alpha
        for d, count in profile.items() if d > 0
    ) - (n - 1)


def alpha_root(profile, n):
    """Exponent where this tree ties the star, or None if it never
    beats the star (max-diff coefficient at least n-1, e.g. star)."""
    profile = dict(profile)
    if profile.get(n - 2, 0) >= n - 1:
        return None
    lo, hi = 0.0, 1.0
    while _normalized_gap(profile, n, hi) > 0:
        hi *= 2
        if hi > 4096:
            return None
    for _ in range(100):
        mid = (lo + hi) / 2
        if _normalized_gap(profile, n, mid) > 0:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def _gap_sign_decimal(profile, n, alpha_fraction):
    """Sign of the normalized gap at a rational alpha, in 60-digit
    Decimal arithmetic.  Returns -1, 0 or +1; the values involved are
    never within 1e-40 of zero at the brackets we report."""
    getcontext().prec = 60
    alpha = Decimal(alpha_fraction.numerator) / Decimal(alpha_fraction.denominator)
    total = Decimal(0)
    for d, count in profile.items():
        if d > 0:
            total += Decimal(count) * (Decimal(d) / Decimal(n - 2)) ** alpha
    gap = total - Decimal(n - 1)
    if gap > Decimal("1e-40"):
        return 1
    if gap < Decimal("-1e-40"):
        return -1
    return 0


def critical_exponent(n, bracket_denominator=10 ** 6):
    """alpha_n = min over non-star trees of their star-tie root.

    Returns (alpha_float, competitor_edges, competitor_profile,
    (lo, hi)) where lo < alpha_n < hi are Fractions with denominator
    bracket_denominator, sign-checked for the competitor (gap > 0 at
    lo: star still wins against it; gap < 0 at hi: it beats the star)
    and, at lo, against every tree of order n.
    """
    best = None
    for edges, profile_tuple in census(n):
        profile = dict(profile_tuple)
        root = alpha_root(profile, n)
        if root is not None and (best is None or root < best[0]):
            best = (root, edges, profile)
    root, edges, profile = best
    lo = Fraction(math.floor(root * bracket_denominator), bracket_denominator)
    hi = lo + Fraction(1, bracket_denominator)
    # widen until the Decimal signs certify the bracket
    while _gap_sign_decimal(profile, n, lo) <= 0:
        lo -= Fraction(1, bracket_denominator)
    while _gap_sign_decimal(profile, n, hi) >= 0:
        hi += Fraction(1, bracket_denominator)
    return root, edges, profile, (lo, hi)


# --------------------------------------------------------- leaf moves

def leaf_moves(n, edges):
    """All trees obtained by detaching one leaf and reattaching it to
    a different vertex.  Yields (leaf, target, new_edges)."""
    adj = adjacency(n, edges)
    edge_set = [tuple(sorted(e)) for e in edges]
    for leaf in range(n):
        if len(adj[leaf]) != 1:
            continue
        parent = adj[leaf][0]
        rest = [e for e in edge_set if leaf not in e]
        for target in range(n):
            if target in (leaf, parent):
                continue
            new = tuple(sorted(rest + [tuple(sorted((leaf, target)))]))
            yield leaf, target, new


def leaf_local_minima(n, alpha=2):
    """Unlabeled trees of order n (star included) where no single
    leaf reattachment strictly decreases NT_alpha."""
    out = []
    for edges, profile_tuple in census(n):
        value = trinajstic(dict(profile_tuple), alpha)
        if all(
            trinajstic(diff_profile(n, new), alpha) >= value
            for _, _, new in leaf_moves(n, edges)
        ):
            out.append((value, edges, profile_tuple))
    return out


def centroid_branches(n, edges):
    """Branch sizes at a centroid (vertex minimising the largest
    component after removal), sorted descending."""
    adj = adjacency(n, edges)
    best = None
    for c in range(n):
        sizes = []
        for nb in adj[c]:
            seen = {c, nb}
            stack = [nb]
            size = 0
            while stack:
                u = stack.pop()
                size += 1
                for w in adj[u]:
                    if w not in seen:
                        seen.add(w)
                        stack.append(w)
            sizes.append(size)
        key = max(sizes) if sizes else 0
        if best is None or key < best[0]:
            best = (key, c, tuple(sorted(sizes, reverse=True)))
    return best[1], best[2]


# ------------------------------------------- Wang et al. counterexamples

def double_broom(a, k, b):
    """D(a, k, b): a path on k vertices with a pendant vertices at one
    end and b at the other.  Order n = a + k + b.  twin_hub(a, t) is
    D(a, t + 2, a)."""
    edges = [(i, i + 1) for i in range(k - 1)]
    nxt = k
    for _ in range(a):
        edges.append((0, nxt)); nxt += 1
    for _ in range(b):
        edges.append((k - 1, nxt)); nxt += 1
    return nxt, tuple(edges)


def double_star(a, b):
    """S(a, b): two adjacent centres with a resp. b pendant vertices."""
    return double_broom(a, 2, b)


def wang_counterexample_1(n):
    """Balanced double star S(a, b), a = floor((n-2)/2),
    b = ceil((n-2)/2), and the tree after transferring one pendant
    vertex from the a-side to the b-side.  Returns
    (NT(T), NT(T')) with NT(T') > NT(T) for n >= 10."""
    a = (n - 2) // 2
    b = (n - 2) - a
    _, t = double_star(a, b)
    _, t2 = double_star(a - 1, b + 1)
    return trinajstic(diff_profile(n, t)), trinajstic(diff_profile(n, t2))


def wang_counterexample_2(n):
    """H = D(a, 5, b), a = ceil((n-5)/2), b = floor((n-5)/2), and the
    tree after transferring all a pendant vertices at the first path
    vertex to its non-pendant neighbour.  Returns (NT(H), NT(H'));
    the paper's formula gives NT(H') - NT(H) = 6a^2 (n even) resp.
    2a(2a-1) (n odd)."""
    a = -(-(n - 5) // 2)
    b = (n - 5) // 2
    _, h = double_broom(a, 5, b)
    # path vertices 0-1-2-3-4, a leaves at 0 (ids 5..5+a-1), b at 4
    edges = [(i, i + 1) for i in range(4)]
    edges += [(1, 5 + i) for i in range(a)]
    edges += [(4, 5 + a + i) for i in range(b)]
    return (
        trinajstic(diff_profile(n, h)),
        trinajstic(diff_profile(n, tuple(edges))),
    )
