"""Exact minimum vertex cover: T graphs, N <= 40, duplicate edges allowed.

Input file in /input: T, then per graph "N M" followed by M edges (u v),
0-indexed. Output one answer per line to /output/<base>.out.
Self-loops force their vertex into every cover.
"""
import os
import sys

sys.setrecursionlimit(10000)


def cover_size(n, adj, forced):
    """Exact minimum vertex cover size via branch and bound on bitmasks."""
    # Remove forced vertices (self-loops); their incident edges are covered.
    alive = 0
    for v in range(n):
        if not (forced >> v) & 1 and adj[v] & ~forced:
            alive |= 1 << v
    base = forced.bit_count()
    if not alive:
        return base
    # Components are independent: solve each and add the answers.
    total, rest = base, alive
    while rest:
        comp = _component(rest, adj)
        rest ^= comp
        total += _solve_component(comp, adj)
    return total


def _component(seed_mask, adj):
    """Bitmask BFS for the component containing the lowest set bit."""
    seed = seed_mask & -seed_mask
    comp, frontier = seed, seed
    while frontier:
        nb, f = 0, frontier
        while f:
            b = f & -f
            nb |= adj[b.bit_length() - 1]
            f ^= b
        frontier = nb & seed_mask & ~comp
        comp |= frontier
    return comp


def _bipartite_cover(comp, adj):
    """Kőnig: min cover = max matching, or None if not bipartite."""
    seed = comp & -comp
    black, white, frontier, is_black = seed, 0, seed, True
    seen = seed
    while frontier:
        nb, f = 0, frontier
        while f:
            b = f & -f
            nb |= adj[b.bit_length() - 1]
            f ^= b
        nb &= comp
        if nb & (black if is_black else white):
            return None
        nxt = nb & ~seen
        seen |= nxt
        if is_black:
            white |= nxt
        else:
            black |= nxt
        frontier, is_black = nxt, not is_black
    match_r, seen_stamp, stamp = [-1] * 40, [0] * 40, [0]

    def augment(u):
        nb = adj[u] & comp
        while nb:
            b = nb & -nb
            v = b.bit_length() - 1
            nb ^= b
            if seen_stamp[v] == stamp[0]:
                continue
            seen_stamp[v] = stamp[0]
            if match_r[v] < 0 or augment(match_r[v]):
                match_r[v] = u
                return True
        return False

    size, m = 0, black
    while m:
        b = m & -m
        m ^= b
        stamp[0] += 1
        if augment(b.bit_length() - 1):
            size += 1
    return size


def _solve_component(comp, adj):
    bip = _bipartite_cover(comp, adj)
    if bip is not None:
        return bip
    # Greedy covers give the initial upper bound. Two tie-break orders
    # (lowest / highest index among max-degree vertices) are cheap and
    # often differ by one, which is a lot of pruning at N = 40.
    best = [comp.bit_count()]
    for reverse in (False, True):
        mask, greedy = comp, 0
        while mask:
            best_v, best_d = -1, -1
            m = mask
            while m:
                b = (1 << (m.bit_length() - 1)) if reverse else (m & -m)
                v = b.bit_length() - 1
                m ^= b
                d = (adj[v] & mask).bit_count()
                if d > best_d:
                    best_v, best_d = v, d
            greedy += 1
            mask = _prune(mask & ~(1 << best_v), adj)
        if greedy < best[0]:
            best[0] = greedy

    def dfs(mask, taken):
        # Kernelize: a leaf's neighbour belongs to some minimum cover,
        # so take it for free and repeat (this cascades on sparse graphs).
        while True:
            leaf_nb = -1
            m = mask
            while m:
                b = m & -m
                v = b.bit_length() - 1
                m ^= b
                nb = adj[v] & mask
                if nb and not nb & (nb - 1):  # degree exactly 1
                    leaf_nb = nb.bit_length() - 1
                    break
            if leaf_nb < 0:
                break
            taken += 1
            mask = _prune(mask & ~(1 << leaf_nb), adj)
            if not mask:
                break
        # Prune: even a perfect finish cannot beat the incumbent.
        if taken >= best[0]:
            return
        if not mask:
            best[0] = taken
            return
        # Lower bound: any maximal matching needs one cover vertex per
        # matched edge, so taken + matching size bounds the finish.
        matched, m = 0, mask
        while m:
            b = m & -m
            v = b.bit_length() - 1
            nb = adj[v] & m
            if nb:
                matched += 1
                m &= ~b & ~(nb & -nb)
            else:
                m ^= b
        if taken + matched >= best[0]:
            return
        # Pick a highest-degree vertex v; branch include v / include N(v).
        pick, pick_d = -1, -1
        m = mask
        while m:
            b = m & -m
            v = b.bit_length() - 1
            m ^= b
            d = (adj[v] & mask).bit_count()
            if d > pick_d:
                pick, pick_d = v, d
        rest = mask & ~(1 << pick)
        dfs(_prune(rest, adj), taken + 1)
        dfs(_prune(mask & ~adj[pick], adj), taken + pick_d)

    dfs(comp, 0)
    return best[0]


def _prune(mask, adj):
    """Drop isolated vertices (no uncovered edge) from mask."""
    m = mask
    while m:
        b = m & -m
        v = b.bit_length() - 1
        m ^= b
        if not adj[v] & mask:
            mask ^= b
    return mask


def main():
    names = sorted(os.listdir("/input"))
    name = names[0]
    with open("/input/" + name, "rb") as f:
        nums = list(map(int, f.read().split()))
    if not nums:
        return
    t, pos, out = nums[0], 1, []
    for _ in range(t):
        n, mm = nums[pos], nums[pos + 1]
        pos += 2
        adj = [0] * n
        forced = 0
        for _ in range(mm):
            u, v = nums[pos], nums[pos + 1]
            pos += 2
            if u == v:
                forced |= 1 << u
            else:
                adj[u] |= 1 << v
                adj[v] |= 1 << u
        out.append(str(cover_size(n, adj, forced)))
    base = name[:-3] if name.endswith(".in") else name
    with open("/output/" + base + ".out", "w") as f:
        f.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
