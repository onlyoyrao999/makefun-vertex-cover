"""Exact minimum vertex cover for batches of up to 64 graphs (N <= 40)."""
import os
import sys
sys.setrecursionlimit(10000)

def solve_graph(n, adj):
    # adj: list of neighbor bitmasks
    # vertices with edges
    active = 0
    for i in range(n):
        if adj[i]:
            active |= 1 << i
    if not active:
        return 0
    total = 0
    rest = active
    while rest:
        # extract one component by layered bitmask BFS, 2-colouring as we go
        seed = rest & -rest
        comp = seed
        black = seed
        white = 0
        frontier = seed
        frontier_black = True
        bip = True
        while frontier:
            nb = 0
            f = frontier
            while f:
                b = f & -f
                nb |= adj[b.bit_length() - 1]
                f ^= b
            nb &= active
            if nb & (black if frontier_black else white):
                bip = False
            nxt = nb & ~comp
            comp |= nxt
            if frontier_black:
                white |= nxt
            else:
                black |= nxt
            frontier = nxt
            frontier_black = not frontier_black
        rest ^= comp
        total += solve_component(comp, adj, bip, black)
    return total

def solve_component(comp, adj, bip, black):
    verts = []
    m = comp
    while m:
        b = m & -m
        verts.append(b.bit_length() - 1)
        m ^= b
    k = len(verts)
    if k == 1:
        return 0
    if bip:
        return max_matching(verts, black, adj, comp)
    deg_sum = 0
    low = 0
    for v in verts:
        d = (adj[v] & comp).bit_count()
        deg_sum += d
        if d <= 2:
            low += 1
    # MIS branching wins on sparse graphs with many low-degree vertices
    # (reductions cascade); Tomita on the complement wins elsewhere.
    if deg_sum < 13 * k // 2 and (deg_sum < 18 * k // 5 or low * 4 >= k):
        return k - mis(comp, adj)
    return k - tomita(comp, adj, verts)

def max_matching(verts, black, adj, comp):
    match_r = [-1] * 40
    seen = [0] * 40
    stamp = [0]
    def try_k(u):
        nb = adj[u] & comp
        while nb:
            b = nb & -nb
            v = b.bit_length() - 1
            nb ^= b
            if seen[v] == stamp[0]:
                continue
            seen[v] = stamp[0]
            if match_r[v] < 0 or try_k(match_r[v]):
                match_r[v] = u
                return True
        return False
    res = 0
    for v in verts:
        if (black >> v) & 1:
            stamp[0] += 1
            if try_k(v):
                res += 1
    return res

def greedy_independent(comp, adj):
    mask = comp
    cnt = 0
    while mask:
        best_v = -1
        best_d = 100
        m = mask
        while m:
            b = m & -m
            v = b.bit_length() - 1
            m ^= b
            d = (adj[v] & mask).bit_count()
            if d < best_d:
                best_d = d
                best_v = v
                if d == 0:
                    break
        cnt += 1
        mask &= ~(adj[best_v] | (1 << best_v))
    return cnt

def mis(comp, adj):
    best = [greedy_independent(comp, adj)]

    def dfs(mask, taken):
        while True:
            if not mask:
                if taken > best[0]:
                    best[0] = taken
                return
            low = -1
            max_v = -1
            max_d = 0
            m = mask
            while m:
                b = m & -m
                v = b.bit_length() - 1
                m ^= b
                d = (adj[v] & mask).bit_count()
                if d <= 1:
                    low = v
                    break
                if d > max_d:
                    max_d = d
                    max_v = v
            if low >= 0:
                taken += 1
                mask &= ~(adj[low] | (1 << low))
                continue
            break
        # clique-cover bound: partition into cliques, alpha <= #cliques
        limit = best[0] - taken
        if mask.bit_count() <= limit:
            return
        cnt = 0
        rest = mask
        while rest:
            cnt += 1
            if cnt > limit:
                break
            cand = rest
            while cand:
                b = cand & -cand
                v = b.bit_length() - 1
                rest ^= b
                cand &= adj[v] & rest
        if cnt <= limit:
            return
        if max_v < 0:
            m = mask
            while m:
                b = m & -m
                v = b.bit_length() - 1
                m ^= b
                d = (adj[v] & mask).bit_count()
                if d > max_d:
                    max_d = d
                    max_v = v
        # exclude max-degree vertex first, then include it
        dfs(mask ^ (1 << max_v), taken)
        dfs(mask & ~(adj[max_v] | (1 << max_v)), taken + 1)

    dfs(comp, 0)
    return best[0]

def tomita(comp, adj, verts):
    # maximum clique in the complement graph = maximum independent set
    cadj = [0] * 40
    for v in verts:
        cadj[v] = comp & ~adj[v] & ~(1 << v)
    # cheap greedy independent sets (both bit directions) as lower bound
    lb = 0
    for reverse in (False, True):
        mask = comp
        cnt = 0
        while mask:
            b = (1 << (mask.bit_length() - 1)) if reverse else (mask & -mask)
            cnt += 1
            mask &= ~(adj[b.bit_length() - 1] | b)
        if cnt > lb:
            lb = cnt
    best = [lb]

    def color_sort(mask):
        ordered = []
        colors = []
        prefix = []
        acc = 0
        color = 0
        rest = mask
        while rest:
            color += 1
            cand = rest
            while cand:
                b = cand & -cand
                v = b.bit_length() - 1
                ordered.append(v)
                colors.append(color)
                prefix.append(acc)
                acc |= b
                rest ^= b
                cand &= ~cadj[v] & rest
        return ordered, colors, prefix

    def expand(ordered, colors, prefix, depth):
        for i in range(len(ordered) - 1, -1, -1):
            if depth + colors[i] <= best[0]:
                return
            v = ordered[i]
            newmask = prefix[i] & cadj[v]
            if newmask:
                o, c, p = color_sort(newmask)
                expand(o, c, p, depth + 1)
            elif depth + 1 > best[0]:
                best[0] = depth + 1

    o, c, p = color_sort(comp)
    if c and c[-1] > best[0]:
        expand(o, c, p, 0)
    return best[0]

def main():
    names = os.listdir('/input')
    name = names[0]
    with open('/input/' + name, 'rb') as f:
        data = f.read()
    nums = list(map(int, data.split()))
    if not nums:
        return
    t = nums[0]
    pos = 1
    out = []
    for _ in range(t):
        n = nums[pos]
        mm = nums[pos + 1]
        pos += 2
        adj = [0] * n
        for _ in range(mm):
            u = nums[pos]
            v = nums[pos + 1]
            pos += 2
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        out.append(str(solve_graph(n, adj)))
    base = name[:-3] if name.endswith('.in') else name
    with open('/output/' + base + '.out', 'w') as f:
        f.write('\n'.join(out) + '\n')

if __name__ == '__main__':
    main()
