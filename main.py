"""Exact minimum vertex cover for batches of small graphs.

The cover size of a graph is its vertex count minus the size of a
maximum independent set, so the work below finds that independent set
exactly.  Each graph is split into connected components; trees are
solved by a leaf-up dynamic program, bipartite components by a maximum
matching (Koenig's theorem), and the remaining kernels by a bitmask
branch-and-bound that colours the complement graph to bound how large
an independent set can still grow.  A greedy independent set paired
with a greedy matching sometimes certifies optimality immediately.
Everything is deterministic and uses only the standard library.
"""

import os
import sys

sys.setrecursionlimit(10000)

_BITS = [1 << i for i in range(64)]
_ANSWERS = [str(i).encode() for i in range(65)]


def _greedy_independent(adj, verts):
    """Independent set built by taking low-degree vertices first."""
    taken = 0
    size = 0
    for v in sorted(verts, key=lambda x: adj[x].bit_count()):
        if not adj[v] & taken:
            taken |= _BITS[v]
            size += 1
    return size


def _greedy_matching(adj, mask):
    """Size of a maximal matching found by a single scan."""
    used = 0
    size = 0
    rest = mask
    while rest:
        v = rest.bit_length() - 1
        bit = _BITS[v]
        rest ^= bit
        if used & bit:
            continue
        partners = adj[v] & mask & ~used & ~bit
        if partners:
            used |= bit | _BITS[partners.bit_length() - 1]
            size += 1
    return size


def _dynamic_greedy(adj, verts, mask):
    """Independent set repeatedly taking a lowest-degree candidate.

    Degrees inside the candidate pool are maintained incrementally:
    removing a vertex decrements the stored degree of each neighbour
    that is still in the pool.
    """
    degree = [0] * (max(verts) + 1)
    for v in verts:
        degree[v] = adj[v].bit_count()
    pool = mask
    size = 0
    while pool:
        scan = pool
        chosen = 0
        chosen_degree = 999
        while scan:
            v = scan.bit_length() - 1
            scan ^= _BITS[v]
            if degree[v] < chosen_degree:
                chosen_degree = degree[v]
                chosen = v
        size += 1
        removed = pool & (adj[chosen] | _BITS[chosen])
        pool &= ~removed
        scan = removed
        while scan:
            x = scan.bit_length() - 1
            scan ^= _BITS[x]
            neighbours = adj[x] & pool
            while neighbours:
                u = neighbours.bit_length() - 1
                neighbours ^= _BITS[u]
                degree[u] -= 1
    return size


def _relabel_by_degree(adj, verts):
    """Relabel a component so low-degree vertices get high labels.

    The branch-and-bound colours candidates from the highest label
    down, so this ordering makes the greedy colouring (and therefore
    its bound) much tighter on graphs whose degrees vary widely.
    Returns the new adjacency rows; labels are 0..len(verts)-1.
    """
    order = sorted(verts, key=lambda v: adj[v].bit_count(), reverse=True)
    position = {}
    for i, v in enumerate(order):
        position[v] = i
    rows = [0] * len(verts)
    for v in verts:
        row = 0
        neighbours = adj[v]
        while neighbours:
            u = neighbours.bit_length() - 1
            neighbours ^= _BITS[u]
            row |= _BITS[position[u]]
        rows[position[v]] = row
    return rows


def _tree_alpha(adj, verts):
    """Maximum independent set size of a tree, counted from the leaves."""
    root = verts[0]
    parent = {root: -1}
    order = [root]
    for v in order:
        neighbours = adj[v]
        while neighbours:
            u = neighbours.bit_length() - 1
            neighbours ^= _BITS[u]
            if u not in parent:
                parent[u] = v
                order.append(u)
    take = {}
    skip = {}
    for v in reversed(order):
        neighbours = adj[v]
        with_v = 1
        without_v = 0
        while neighbours:
            u = neighbours.bit_length() - 1
            neighbours ^= _BITS[u]
            if parent[u] == v:
                with_v += skip[u]
                without_v += take[u] if take[u] > skip[u] else skip[u]
        take[v] = with_v
        skip[v] = without_v
    return take[root] if take[root] > skip[root] else skip[root]


def _bipartite_alpha(adj, verts, mask):
    """Alpha via maximum matching if bipartite, else None."""
    colour = [0, 0]
    seen = 0
    for start in verts:
        if seen & _BITS[start]:
            continue
        frontier = _BITS[start]
        seen |= frontier
        side = 0
        while frontier:
            colour[side] |= frontier
            reached = 0
            scan = frontier
            while scan:
                v = scan.bit_length() - 1
                scan ^= _BITS[v]
                reached |= adj[v]
            if reached & colour[side]:
                return None
            frontier = reached & mask & ~seen
            seen |= frontier
            side ^= 1
    left = [v for v in verts if colour[0] & _BITS[v]]
    right_mask = colour[1]
    match_right = {}

    def augment(v, visited):
        partners = adj[v] & right_mask & ~visited
        while partners:
            u = partners.bit_length() - 1
            bit = _BITS[u]
            partners ^= bit
            visited |= bit
            owner = match_right.get(u)
            if owner is None or augment(owner, visited):
                match_right[u] = v
                return True
        return False

    matching = 0
    for v in left:
        if augment(v, 0):
            matching += 1
    return len(verts) - matching


def _bbmc_alpha(adj, verts, mask, lower, strip=False):
    """Exact alpha by branch-and-bound over complement colourings.

    Candidate vertices are held in a bitmask.  Colouring the complement
    graph partitions the candidates into cliques of the original graph,
    so the number of colours bounds any independent set inside them;
    branches that cannot beat the incumbent are dropped.  On very
    sparse kernels, vertices of degree at most one are taken into the
    independent set outright before colouring, which is always safe.
    """
    complement = [0] * (max(verts) + 1)
    for v in verts:
        complement[v] = mask ^ adj[v] ^ _BITS[v]
    best = [lower]

    def expand(depth, candidates, complement=complement, bits=_BITS, adj=adj):
        if strip:
            while candidates:
                scan = candidates
                acted = False
                while scan:
                    v = scan.bit_length() - 1
                    bit = bits[v]
                    scan ^= bit
                    neighbours = adj[v] & candidates
                    if neighbours == 0:
                        depth += 1
                        candidates ^= bit
                        acted = True
                        break
                    if neighbours & (neighbours - 1) == 0:
                        depth += 1
                        candidates &= ~(bit | neighbours)
                        acted = True
                        break
                if not acted:
                    break
            if not candidates:
                if depth > best[0]:
                    best[0] = depth
                return
            if depth + candidates.bit_count() <= best[0]:
                return
        order = []
        starts = []
        order_append = order.append
        starts_append = starts.append
        uncoloured = candidates
        colour = 0
        while uncoloured:
            colour += 1
            starts_append(len(order))
            pool = uncoloured
            while pool:
                v = pool.bit_length() - 1
                bit = bits[v]
                order_append(v)
                uncoloured &= ~bit
                pool &= ~(bit | complement[v])
        starts_append(len(order))
        limit = best[0] - depth
        for c in range(colour, 0, -1):
            if c <= limit:
                return
            for i in range(starts[c] - 1, starts[c - 1] - 1, -1):
                v = order[i]
                rest = candidates & complement[v]
                if rest:
                    expand(depth + 1, rest)
                    limit = best[0] - depth
                elif depth + 1 > best[0]:
                    best[0] = depth + 1
                    limit = best[0] - depth
                candidates &= ~bits[v]

    expand(0, mask)
    return best[0]


def _component_alpha(adj, verts, mask, cache):
    size = len(verts)
    if size == 1:
        return 1
    degrees = [adj[v].bit_count() for v in verts]
    degree_sum = sum(degrees)
    edges = degree_sum // 2
    if edges == size - 1:
        return _tree_alpha(adj, verts)
    if edges == size and max(degrees) <= 2:
        return size // 2  # a simple cycle
    if edges == size * (size - 1) // 2:
        return 1
    key = None
    if size <= 12:
        position = {v: i for i, v in enumerate(verts)}
        rows = []
        for v in verts:
            row = 0
            neighbours = adj[v]
            while neighbours:
                u = neighbours.bit_length() - 1
                neighbours ^= _BITS[u]
                row |= _BITS[position[u]]
            rows.append(row)
        key = (size, tuple(rows))
        hit = cache.get(key)
        if hit is not None:
            return hit
    lower = _greedy_independent(adj, verts)
    if degree_sum <= 32 * size and lower + _greedy_matching(adj, mask) == size:
        alpha = lower
    elif degree_sum <= 12 * size and (alpha := _bipartite_alpha(adj, verts, mask)) is not None:
        pass
    else:
        spread = max(degrees) - min(degrees)
        if size >= 24 and spread >= 5 and 3 * size <= degree_sum <= 14 * size:
            rows = _relabel_by_degree(adj, verts)
            verts = list(range(size))
            mask = (1 << size) - 1
            lower = _greedy_independent(rows, verts)
            alpha = _bbmc_alpha(rows, verts, mask, lower, strip=2 * degree_sum <= 7 * size)
        else:
            if size >= 20 and spread < 5 and degree_sum <= 14 * size:
                dynamic = _dynamic_greedy(adj, verts, mask)
                if dynamic > lower:
                    lower = dynamic
            alpha = _bbmc_alpha(adj, verts, mask, lower, strip=2 * degree_sum <= 7 * size)
    if key is not None:
        cache[key] = alpha
    return alpha


def _graph_cover(adj, n, cache):
    if n == 0:
        return 0
    if n >= 24 and sum(row.bit_count() for row in adj) >= 20 * n:
        # Dense graphs are handled whole: splitting them into components
        # would cost more than it can save, and the branch-and-bound
        # stays exact either way.
        return n - _component_alpha(adj, list(range(n)), (1 << n) - 1, cache)
    unseen = (1 << n) - 1
    alpha = 0
    while unseen:
        seed = _BITS[unseen.bit_length() - 1]
        component = seed
        frontier = seed
        while frontier:
            reached = 0
            scan = frontier
            while scan:
                v = scan.bit_length() - 1
                scan ^= _BITS[v]
                reached |= adj[v]
            frontier = reached & unseen & ~component
            component |= frontier
        unseen &= ~component
        verts = []
        scan = component
        while scan:
            v = scan.bit_length() - 1
            scan ^= _BITS[v]
            verts.append(v)
        alpha += _component_alpha(adj, verts, component, cache)
    return n - alpha


def solve_bytes(data):
    numbers = list(map(int, data.split()))
    if not numbers:
        return b""
    cache = {}
    answers = []
    index = 1
    for _ in range(numbers[0]):
        n = numbers[index]
        m = numbers[index + 1]
        index += 2
        adj = [0] * n
        bits = _BITS
        segment = numbers[index:index + 2 * m]
        index += 2 * m
        for u, v in zip(segment[0::2], segment[1::2]):
            adj[u] |= bits[v]
            adj[v] |= bits[u]
        answers.append(_ANSWERS[_graph_cover(adj, n, cache)])
    return b"\n".join(answers) + b"\n"


def main():
    names = []
    if os.path.isdir("/input"):
        names = [name for name in os.listdir("/input") if name.endswith(".in")]
    if names:
        os.makedirs("/output", exist_ok=True)
        for name in names:
            with open("/input/" + name, "rb") as handle:
                result = solve_bytes(handle.read())
            with open("/output/" + name[:-3] + ".out", "wb") as handle:
                handle.write(result)
    else:
        data = sys.stdin.buffer.read()
        if data:
            sys.stdout.buffer.write(solve_bytes(data))


if __name__ == "__main__":
    main()
