"""Minimum vertex cover size for a batch of small graphs (N <= 40).

Answer per graph = N - alpha(G), alpha = maximum independent set size.
Each connected component is solved exactly by whichever of two bitmask
searches suits its density:

* sparse components: branch-and-reduce on the independent set --
  degree <= 1 vertices are taken (a leaf is in some maximum
  independent set), a degree-2 remainder is a disjoint union of
  cycles, otherwise branch on a maximum-degree vertex (take it and
  drop its neighbours, or leave it), memoised on the vertex mask;
* denser components: Tomita-style maximum-clique branch and bound on
  the complement graph, with greedy-colouring bounds and a greedy
  independent set as the starting lower bound.

I/O: grading reads the only file in /input/<id>.in and writes
/output/<id>.out.  With no /input file, stdin -> stdout is used.
"""

import os
import sys

sys.setrecursionlimit(10000)


def alpha_sparse(adj, mask, memo):
    """Maximum independent set size of the induced subgraph on mask."""
    got = memo.get(mask)
    if got is not None:
        return got
    leaf = -1
    leaf_nbrs = 0
    best_v = -1
    best_deg = 1
    mm = mask
    while mm:
        b = mm & -mm
        v = b.bit_length() - 1
        mm ^= b
        nbrs = adj[v] & mask
        deg = nbrs.bit_count()
        if deg <= 1:
            leaf = v
            leaf_nbrs = nbrs
            break
        if deg > best_deg:
            best_deg = deg
            best_v = v
    if leaf >= 0:
        result = 1 + alpha_sparse(adj, mask & ~((1 << leaf) | leaf_nbrs), memo)
    elif best_v < 0:
        # Empty, or every degree is 2: disjoint cycles.
        result = 0
        m = mask
        while m:
            lsb = m & -m
            comp = lsb
            frontier = lsb
            while frontier:
                nxt = 0
                f = frontier
                while f:
                    b = f & -f
                    nxt |= adj[b.bit_length() - 1]
                    f ^= b
                frontier = nxt & m & ~comp
                comp |= frontier
            result += comp.bit_count() // 2
            m &= ~comp
    else:
        bit = 1 << best_v
        take = 1 + alpha_sparse(adj, mask & ~(bit | adj[best_v]), memo)
        leave = alpha_sparse(adj, mask & ~bit, memo)
        result = take if take > leave else leave
    memo[mask] = result
    return result


def alpha_dense(n, adj):
    """Maximum independent set size via max clique on the complement."""
    full = (1 << n) - 1
    comp = [full ^ adj[i] ^ (1 << i) for i in range(n)]

    # Greedy independent set (minimum degree first) as lower bound.
    cand = full
    best = 0
    while cand:
        bv = -1
        bd = n + 1
        mm = cand
        while mm:
            b = mm & -mm
            v = b.bit_length() - 1
            mm ^= b
            deg = (adj[v] & cand).bit_count()
            if deg < bd:
                bd = deg
                bv = v
        best += 1
        cand &= ~((1 << bv) | adj[bv])

    def colour_sort(p):
        ordered = []
        colours = []
        colour = 0
        while p:
            colour += 1
            class_mask = 0
            rest = []
            for v in p:
                if comp[v] & class_mask == 0:
                    class_mask |= 1 << v
                    ordered.append(v)
                    colours.append(colour)
                else:
                    rest.append(v)
            p = rest
        return ordered, colours

    def expand(rsize, p, colours):
        nonlocal best
        for i in range(len(p) - 1, -1, -1):
            if rsize + colours[i] <= best:
                return
            v = p[i]
            cv = comp[v]
            new_p = [u for u in p[:i] if (cv >> u) & 1]
            if new_p:
                ordered, new_colours = colour_sort(new_p)
                expand(rsize + 1, ordered, new_colours)
            elif rsize + 1 > best:
                best = rsize + 1

    order = sorted(range(n), key=lambda v: adj[v].bit_count())
    ordered, colours = colour_sort(order)
    if colours and colours[-1] > best:
        expand(0, ordered, colours)
    return best


def solve_graph(n, adj):
    if n == 0:
        return 0
    cover = 0
    remaining = (1 << n) - 1
    while remaining:
        # One connected component by flood fill.
        lsb = remaining & -remaining
        comp_mask = lsb
        frontier = lsb
        while frontier:
            nxt = 0
            f = frontier
            while f:
                b = f & -f
                nxt |= adj[b.bit_length() - 1]
                f ^= b
            frontier = nxt & remaining & ~comp_mask
            comp_mask |= frontier
        remaining &= ~comp_mask
        size = comp_mask.bit_count()
        if size == 1:
            continue  # isolated vertex: never in a minimum cover
        deg_sum = 0
        verts = []
        mm = comp_mask
        while mm:
            b = mm & -mm
            v = b.bit_length() - 1
            mm ^= b
            verts.append(v)
            deg_sum += (adj[v] & comp_mask).bit_count()
        if deg_sum <= 4.2 * size:
            alpha = alpha_sparse(adj, comp_mask, {})
        elif size == n:
            alpha = alpha_dense(n, adj)
        else:
            pos = {v: i for i, v in enumerate(verts)}
            local = [0] * size
            for i, v in enumerate(verts):
                mask = 0
                nbrs = adj[v] & comp_mask
                while nbrs:
                    b = nbrs & -nbrs
                    mask |= 1 << pos[b.bit_length() - 1]
                    nbrs ^= b
                local[i] = mask
            alpha = alpha_dense(size, local)
        cover += size - alpha
    return cover


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    t = nums[0]
    idx = 1
    out = []
    for _ in range(t):
        if idx + 1 >= len(nums):
            break
        n = nums[idx]
        m = nums[idx + 1]
        idx += 2
        adj = [0] * n
        for _ in range(m):
            u = nums[idx]
            v = nums[idx + 1]
            idx += 2
            if u != v:
                adj[u] |= 1 << v
                adj[v] |= 1 << u
        out.append(str(solve_graph(n, adj)))
    return "\n".join(out) + ("\n" if out else "")


def main():
    name = None
    try:
        for entry in sorted(os.listdir("/input")):
            if entry.endswith(".in"):
                name = entry
                break
    except OSError:
        name = None
    if name is not None:
        with open(os.path.join("/input", name), "rb") as fh:
            data = fh.read()
        result = solve(data)
        os.makedirs("/output", exist_ok=True)
        with open(os.path.join("/output", name[:-3] + ".out"), "w") as fh:
            fh.write(result)
    else:
        sys.stdout.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
