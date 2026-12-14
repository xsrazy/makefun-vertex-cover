"""Exact minimum vertex cover for small graphs (N <= 40, T <= 64).

Strategy ("Exact MVC: Component Kernel"):
  * Vertices with a self-loop are forced into every cover.
  * Leaf reduction: for a leaf v with neighbour u, some minimum cover
    contains u, so u can be taken and removed.
  * The remaining graph is split into connected components, each solved
    independently and summed.
  * A bipartite component is solved exactly by Koenig's theorem:
    size of a minimum vertex cover equals size of a maximum matching
    (found with augmenting paths).
  * A general component uses MVC = n - alpha, where alpha is the size of
    a maximum independent set, i.e. a maximum clique in the complement
    graph.  That clique is found with a Tomita-style bitmask
    branch-and-bound using a greedy-colouring upper bound.

Input format: first integer T, then T graphs.  Each graph is "N M"
followed by M edges "u v" with 0-based vertices; duplicate edges are
allowed.  Output is one integer per graph.

I/O modes: if /input contains .in files, each is solved into
/output/<name>.out; otherwise stdin is read and stdout written.
Standard library only, deterministic, no network.
"""

import os
import sys
sys.setrecursionlimit(10000)


# ---------------------------------------------------------------- matching

def _max_matching(left_adj, n_right):
    """Maximum bipartite matching via augmenting paths (Kuhn's algorithm).

    left_adj[i] is the list of right-side neighbours of left vertex i.
    Returns the size of a maximum matching.
    """
    match_right = [-1] * n_right

    def augment(u, seen):
        for w in left_adj[u]:
            if seen[w]:
                continue
            seen[w] = True
            if match_right[w] == -1 or augment(match_right[w], seen):
                match_right[w] = u
                return True
        return False

    size = 0
    # Visit high-degree left vertices first; tends to find augmenting
    # paths sooner.  The order does not affect correctness.
    order = sorted(range(len(left_adj)), key=lambda i: -len(left_adj[i]))
    for u in order:
        if augment(u, [False] * n_right):
            size += 1
    return size


# ------------------------------------------------------------- max clique

def _colour_sort(mask, adj):
    """Greedily colour the vertices in ``mask``.

    Returns (order, colours): vertices grouped by colour class with
    non-decreasing colour numbers.  Colour classes are independent sets
    in the graph given by ``adj``, so colours[i] bounds the size of any
    clique inside order[:i + 1].
    """
    order = []
    colours = []
    remaining = mask
    colour = 0
    while remaining:
        colour += 1
        avail = remaining
        while avail:
            lsb = avail & -avail
            v = lsb.bit_length() - 1
            order.append(v)
            colours.append(colour)
            remaining &= ~lsb
            avail &= ~lsb
            avail &= ~adj[v]  # neighbours of v need a different colour
    return order, colours


def _popcount(mask):
    """Number of set bits in a vertex bitmask."""
    return bin(mask).count("1")


def _greedy_clique_lower_bound(adj, n):
    """Best clique size found by simple greedy passes (a lower bound).

    One pass follows descending degree order; the remaining passes force
    each vertex to be tried first.  The result seeds the branch-and-bound
    incumbent so weak branches are pruned from the start.
    """
    best = 0
    degree_order = sorted(range(n), key=lambda v: -_popcount(adj[v]))
    starts = [degree_order] + [[s] + [v for v in degree_order if v != s]
                               for s in range(n)]
    for seq in starts:
        clique_mask = 0
        size = 0
        for v in seq:
            if clique_mask & ~adj[v] == 0:  # v adjacent to whole clique
                clique_mask |= 1 << v
                size += 1
        if size > best:
            best = size
    return best


def _max_clique_size(adj, n):
    """Size of a maximum clique; adj[v] is a neighbour bitmask (no self)."""
    if n == 0:
        return 0
    best = [_greedy_clique_lower_bound(adj, n)]

    def expand(mask, depth):
        order, colours = _colour_sort(mask, adj)
        for i in range(len(order) - 1, -1, -1):
            if depth + colours[i] <= best[0]:
                return
            v = order[i]
            new_mask = mask & adj[v]
            if new_mask:
                expand(new_mask, depth + 1)
            elif depth + 1 > best[0]:
                best[0] = depth + 1
            mask &= ~(1 << v)

    expand((1 << n) - 1, 0)
    return best[0]


# ------------------------------------------------------------ component

def _solve_component(verts, adj_mask):
    """Minimum vertex cover size of one connected component.

    ``verts`` are the original vertex ids; ``adj_mask`` maps each such id
    to a neighbour bitmask over original ids.
    """
    k = len(verts)
    if k == 1:
        return 0
    index = {v: i for i, v in enumerate(verts)}
    local_adj = [0] * k
    for v in verts:
        m = 0
        nb = adj_mask[v]
        while nb:
            lsb = nb & -nb
            u = lsb.bit_length() - 1
            if u in index:
                m |= 1 << index[u]
            nb &= ~lsb
        local_adj[index[v]] = m

    # Try a bipartite colouring.
    colour = [-1] * k
    colour[0] = 0
    stack = [0]
    bipartite = True
    while stack and bipartite:
        v = stack.pop()
        nb = local_adj[v]
        while nb:
            lsb = nb & -nb
            u = lsb.bit_length() - 1
            if colour[u] == -1:
                colour[u] = colour[v] ^ 1
                stack.append(u)
            elif colour[u] == colour[v]:
                bipartite = False
                break
            nb &= ~lsb

    if bipartite:
        left = [v for v in range(k) if colour[v] == 0]
        right_index = {v: i for i, v in enumerate(
            v for v in range(k) if colour[v] == 1)}
        left_adj = []
        for v in left:
            neighbours = []
            nb = local_adj[v]
            while nb:
                lsb = nb & -nb
                neighbours.append(right_index[lsb.bit_length() - 1])
                nb &= ~lsb
            left_adj.append(neighbours)
        return _max_matching(left_adj, len(right_index))

    # General component: MVC = k - alpha, alpha = max clique of complement.
    # Relabel by complement degree (descending) to strengthen colouring.
    full = (1 << k) - 1
    comp_adj = [full & ~local_adj[v] & ~(1 << v) for v in range(k)]
    perm = sorted(range(k), key=lambda v: -bin(comp_adj[v]).count("1"))
    pos = [0] * k
    for new_i, old_v in enumerate(perm):
        pos[old_v] = new_i
    relabelled = [0] * k
    for old_v in range(k):
        m = 0
        nb = comp_adj[old_v]
        while nb:
            lsb = nb & -nb
            m |= 1 << pos[lsb.bit_length() - 1]
            nb &= ~lsb
        relabelled[pos[old_v]] = m
    alpha = _max_clique_size(relabelled, k)
    return k - alpha


# ------------------------------------------------------------------ graph

def solve_one(n, edges):
    """Exact minimum vertex cover size of one graph."""
    if n <= 0:
        return 0
    adj = [0] * n
    alive = [True] * n
    answer = 0

    for u, v in edges:
        if not (0 <= u < n and 0 <= v < n):
            continue
        if u == v:
            if alive[u]:
                alive[u] = False
                answer += 1
        else:
            adj[u] |= 1 << v
            adj[v] |= 1 << u

    # Clear adjacency bits pointing at removed (forced) vertices.
    for v in range(n):
        if not alive[v]:
            adj[v] = 0
    for v in range(n):
        if alive[v]:
            m = adj[v]
            cleaned = 0
            while m:
                lsb = m & -m
                if alive[lsb.bit_length() - 1]:
                    cleaned |= lsb
                m &= ~lsb
            adj[v] = cleaned

    # Leaf reduction, repeated: a leaf's neighbour can always be taken.
    changed = True
    while changed:
        changed = False
        for v in range(n):
            if not alive[v]:
                continue
            deg_mask = adj[v]
            if deg_mask and (deg_mask & (deg_mask - 1)) == 0:
                u = deg_mask.bit_length() - 1
                if alive[u]:
                    alive[u] = False
                    answer += 1
                    # Detach u from all its neighbours.
                    nb = adj[u]
                    while nb:
                        lsb = nb & -nb
                        adj[lsb.bit_length() - 1] &= ~(1 << u)
                        nb &= ~lsb
                    adj[u] = 0
                    changed = True

    # Split what is left into connected components.
    visited = [False] * n
    for start in range(n):
        if not alive[start] or visited[start] or adj[start] == 0:
            visited[start] = True
            continue
        component = []
        stack = [start]
        visited[start] = True
        while stack:
            v = stack.pop()
            component.append(v)
            nb = adj[v]
            while nb:
                lsb = nb & -nb
                u = lsb.bit_length() - 1
                if not visited[u]:
                    visited[u] = True
                    stack.append(u)
                nb &= ~lsb
        answer += _solve_component(component, adj)
    return answer


def solve_text(text):
    """Solve a whole input text; return the output text."""
    data = list(map(int, text.split()))
    if not data:
        return ""
    pos = 0
    t = data[pos]
    pos += 1
    out_lines = []
    for _ in range(t):
        if pos + 1 >= len(data):
            break
        n, m = data[pos], data[pos + 1]
        pos += 2
        edges = []
        for _ in range(m):
            if pos + 1 >= len(data):
                break
            edges.append((data[pos], data[pos + 1]))
            pos += 2
        out_lines.append(str(solve_one(n, edges)))
    return "\n".join(out_lines) + ("\n" if out_lines else "")


def main():
    input_dir = "/input"
    in_files = []
    if os.path.isdir(input_dir):
        in_files = sorted(f for f in os.listdir(input_dir)
                          if f.endswith(".in"))
    if in_files:
        os.makedirs("/output", exist_ok=True)
        for name in in_files:
            with open(os.path.join(input_dir, name), "r",
                      encoding="utf-8") as fh:
                result = solve_text(fh.read())
            out_name = name[:-3] + ".out"
            with open(os.path.join("/output", out_name), "w",
                      encoding="utf-8") as fh:
                fh.write(result)
    else:
        sys.stdout.write(solve_text(sys.stdin.read()))


if __name__ == "__main__":
    main()
