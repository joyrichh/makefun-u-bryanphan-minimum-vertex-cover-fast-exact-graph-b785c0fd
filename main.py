"""Exact minimum vertex cover, batch of graphs (N <= 40, T <= 64).

Layered exact kernel, all bitmask based:
  1. connected-component split (mask-frontier BFS);
  2. bipartite components solved exactly by Koenig's theorem
     (size of a maximum matching, Kuhn augmenting paths);
  3. kernel reductions: isolated vertices dropped, degree-1 vertices
     force their neighbour into the cover, universal vertices are taken;
  4. remaining components: bitmask branch-and-bound on a maximum-degree
     vertex (take v, or exclude v and take all its neighbours) with a
     maximal-matching lower bound, a greedy upper bound and memoisation
     for small / sparse / low-cover components, and a maximum-clique
     branch-and-bound with greedy-colouring bound on the complement
     (= maximum independent set, tau = n - alpha) for the rest, where
     the colouring bound is far stronger.

Reads /input/<id>.in, writes /output/<id>.out (one integer per line).
argv[1]/argv[2] and stdin/stdout are harmless local-testing fallbacks.
Only os/sys are imported, to keep startup CPU minimal.
"""
import os
import sys

BITS = [1 << i for i in range(64)]


def _matching_lb(adj, mask):
    """Greedy maximal matching size: a lower bound on tau(mask)."""
    lb = 0
    m = mask
    while m:
        lsb = m & -m
        v = lsb.bit_length() - 1
        nb = adj[v] & m
        if nb:
            lb += 1
            m &= ~lsb
            m &= ~(nb & -nb)
        else:
            m ^= lsb
    return lb


def _greedy_ub(adj, mask):
    """Max-degree greedy cover size: an upper bound on tau(mask)."""
    ub = 0
    m = mask
    while m:
        best_v = -1
        best_d = 0
        mm = m
        while mm:
            lsb = mm & -mm
            v = lsb.bit_length() - 1
            d = (adj[v] & m).bit_count()
            if d > best_d:
                best_d = d
                best_v = v
            mm ^= lsb
        if best_d == 0:
            break
        ub += 1
        m &= ~BITS[best_v]
    return ub


def _bipartite_tau(adj, left, right):
    """Maximum matching size in a bipartite graph (Koenig)."""
    match_r = [-1] * 64
    # Greedy warm start, then Kuhn augmentations for unmatched left vertices.
    left_vs = []
    m = left
    while m:
        lsb = m & -m
        left_vs.append(lsb.bit_length() - 1)
        m ^= lsb
    left_vs.sort(key=lambda v: (adj[v] & right).bit_count())
    matched_left = [False] * 64
    size = 0
    for u in left_vs:
        nb = adj[u] & right
        while nb:
            lsb = nb & -nb
            w = lsb.bit_length() - 1
            if match_r[w] < 0:
                match_r[w] = u
                matched_left[u] = True
                size += 1
                break
            nb ^= lsb

    def augment(u, seen):
        nb = adj[u] & right
        while nb:
            lsb = nb & -nb
            w = lsb.bit_length() - 1
            nb ^= lsb
            if seen[w]:
                continue
            seen[w] = True
            if match_r[w] < 0 or augment(match_r[w], seen):
                match_r[w] = u
                return True
        return False

    for u in left_vs:
        if not matched_left[u] and augment(u, [False] * 64):
            size += 1
    return size


def _vc_branch(adj, mask, memo):
    """Exact tau(mask) by max-degree branching with bounds + memo."""
    add = 0
    while True:
        if not mask:
            return add
        # Kernel reductions: isolated out, leaf -> take neighbour,
        # universal -> take it (when other vertices remain).
        n = mask.bit_count()
        reduced = False
        m = mask
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            nb = adj[v] & mask
            d = nb.bit_count()
            if d == 0:
                mask ^= lsb
                reduced = True
            elif d == 1:
                add += 1
                mask &= ~nb
                mask ^= lsb
                reduced = True
                break
            elif d == n - 1 and n > 1:
                # A universal vertex can always be taken: excluding it
                # forces every other vertex into the cover.
                add += 1
                mask ^= lsb
                reduced = True
                break
            m ^= lsb
        if not reduced:
            break
    if not mask:
        return add
    hit = memo.get(mask)
    if hit is not None:
        return add + hit
    lb = _matching_lb(adj, mask)
    ub = _greedy_ub(adj, mask)
    if lb >= ub:
        memo[mask] = lb
        return add + lb
    # Branch on a maximum-degree vertex v:
    #   take v                -> 1 + tau(mask - v)
    #   exclude v             -> deg(v) + tau(mask - v - N(v))
    best_v = -1
    best_d = -1
    best_nb = 0
    m = mask
    while m:
        lsb = m & -m
        v = lsb.bit_length() - 1
        nb = adj[v] & mask
        d = nb.bit_count()
        if d > best_d:
            best_d = d
            best_v = v
            best_nb = nb
        m ^= lsb
    rest = mask & ~BITS[best_v]
    a = 1 + _vc_branch(adj, rest, memo)
    rest2 = rest & ~best_nb
    if best_d + _matching_lb(adj, rest2) < a:
        b = best_d + _vc_branch(adj, rest2, memo)
        if b < a:
            a = b
    memo[mask] = a
    return add + a


def _alpha_clique(adj, mask):
    """Maximum independent set size in (adj, mask), via maximum clique
    branch-and-bound with greedy colouring on the complement graph."""
    # Complement adjacency, restricted to mask.
    comp = [0] * 64
    m = mask
    while m:
        lsb = m & -m
        v = lsb.bit_length() - 1
        comp[v] = mask & ~adj[v] & ~lsb
        m ^= lsb
    # Initial lower bound: greedy independent sets (dynamic min-degree,
    # and static ascending-degree order).
    best = 0
    cand = mask
    cnt = 0
    while cand:
        best_v = -1
        best_d = 100
        mm = cand
        while mm:
            lsb = mm & -mm
            v = lsb.bit_length() - 1
            d = (adj[v] & cand).bit_count()
            if d < best_d:
                best_d = d
                best_v = v
            mm ^= lsb
        cnt += 1
        cand &= ~BITS[best_v]
        cand &= ~adj[best_v]
    best = cnt
    order = []
    m = mask
    while m:
        lsb = m & -m
        order.append(lsb.bit_length() - 1)
        m ^= lsb
    order.sort(key=lambda v: (adj[v] & mask).bit_count())
    cand = mask
    cnt = 0
    for v in order:
        if cand & BITS[v]:
            cnt += 1
            cand &= comp[v]
    if cnt > best:
        best = cnt

    def expand(depth, p):
        nonlocal best
        # Greedy colouring of p in the complement graph.
        verts = []
        colors = []
        rest = p
        color = 0
        while rest:
            color += 1
            q = rest
            while q:
                lsb = q & -q
                v = lsb.bit_length() - 1
                verts.append(v)
                colors.append(color)
                rest &= ~lsb
                q &= ~lsb
                q &= ~comp[v]
        for i in range(len(verts) - 1, -1, -1):
            if depth + colors[i] <= best:
                return
            v = verts[i]
            new_p = p & comp[v]
            if new_p:
                expand(depth + 1, new_p)
            elif depth + 1 > best:
                best = depth + 1
            p &= ~BITS[v]

    expand(0, mask)
    return best


def _solve_mask(adj, mask, memo):
    """Exact tau for the subgraph induced by mask (any structure)."""
    total = 0
    while mask:
        # One connected component, with BFS bipartition by mask frontier.
        seed = mask & -mask
        left = seed
        right = 0
        comp = seed
        frontier = seed
        side = 0
        while frontier:
            nxt = 0
            m = frontier
            while m:
                lsb = m & -m
                nxt |= adj[lsb.bit_length() - 1]
                m ^= lsb
            nxt &= mask & ~comp
            if not nxt:
                break
            if side == 0:
                right |= nxt
            else:
                left |= nxt
            comp |= nxt
            frontier = nxt
            side ^= 1
        mask &= ~comp
        n = comp.bit_count()
        if n == 1:
            continue
        # Bipartite iff no edge lies inside one part.
        bip = True
        for part in (left, right):
            m = part
            while m:
                lsb = m & -m
                if adj[lsb.bit_length() - 1] & part:
                    bip = False
                    break
                m ^= lsb
            if not bip:
                break
        if bip:
            # Match from the smaller side.
            if left.bit_count() <= right.bit_count():
                total += _bipartite_tau(adj, left, right)
            else:
                total += _bipartite_tau(adj, right, left)
            continue
        total += _solve_nonbip(adj, comp, memo)
    return total


def _solve_nonbip(adj, comp, memo):
    n = comp.bit_count()
    # Degree scan: complete graph, universal vertices, leaves.
    universals = 0
    leaf_nb = 0
    leaves = 0
    deg_sum = 0
    m = comp
    while m:
        lsb = m & -m
        v = lsb.bit_length() - 1
        nb = adj[v] & comp
        d = nb.bit_count()
        deg_sum += d
        if d == n - 1:
            universals |= lsb
        elif d == 1:
            leaves |= lsb
            leaf_nb |= nb
        m ^= lsb
    if universals == comp:
        return n - 1
    if universals:
        # Taking every universal vertex is optimal when a non-universal
        # remainder exists (see spec notes); recurse on the remainder.
        return universals.bit_count() + _solve_mask(adj, comp & ~universals, memo)
    if leaves:
        # Taking every leaf neighbour simultaneously is optimal.
        rest = comp & ~leaves & ~leaf_nb
        return leaf_nb.bit_count() + _solve_mask(adj, rest, memo)
    lb = _matching_lb(adj, comp)
    # Engine choice, from measured crossovers on N=40 batches: the
    # vertex-cover branching wins only on very sparse components
    # (average degree <= 2.5) or when a small cover is already in hand;
    # the colouring-bounded clique search wins everywhere else
    # (e.g. random cubic: ~4x faster than cover branching).
    if deg_sum * 2 <= 5 * n or lb <= 11:
        ub = _greedy_ub(adj, comp)
        if lb >= ub:
            return lb
        if deg_sum * 2 <= 5 * n or ub <= 11:
            return _vc_branch(adj, comp, memo)
    return n - _alpha_clique(adj, comp)


def solve_batch(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    idx = 0
    t = nums[idx]
    idx += 1
    out = []
    bits = BITS
    for _ in range(t):
        n = nums[idx]
        m_edges = nums[idx + 1]
        idx += 2
        adj = [0] * n
        end = idx + 2 * m_edges
        for u, v in zip(nums[idx:end:2], nums[idx + 1:end:2]):
            if u != v:
                adj[u] |= bits[v]
                adj[v] |= bits[u]
        idx = end
        mask = 0
        for v in range(n):
            if adj[v]:
                mask |= bits[v]
        out.append(str(_solve_mask(adj, mask, {})) if mask else "0")
    return "\n".join(out) + "\n"


def main():
    data = None
    out_path = None
    try:
        names = [x for x in os.listdir("/input") if x.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = sorted(names)[0]
        with open("/input/" + name, "rb") as f:
            data = f.read()
        out_path = "/output/" + name[:-3] + ".out"
    elif len(sys.argv) > 1:
        with open(sys.argv[1], "rb") as f:
            data = f.read()
        if len(sys.argv) > 2:
            out_path = sys.argv[2]
    else:
        data = sys.stdin.buffer.read()
    result = solve_batch(data)
    if out_path:
        try:
            os.makedirs("/output", exist_ok=True)
        except OSError:
            pass
        with open(out_path, "w") as f:
            f.write(result)
    else:
        sys.stdout.write(result)


if __name__ == "__main__":
    main()
