#!/usr/bin/env python3
"""Exact minimum vertex cover for graphs of up to 40 vertices.

Strategy (design: GPT+, "Exact MVC: Component Kernel"):
  * split each graph into connected components and solve them separately,
  * bipartite components are finished with Koenig's theorem
    (minimum vertex cover = maximum matching, found by augmenting paths),
  * general components use MVC = n - alpha, where alpha is the size of a
    maximum clique in the complement graph, found with a Tomita-style
    bitmask branch-and-bound using greedy colouring bounds.

Input : T, then T graphs, each "N M" followed by M undirected edges "u v"
        (0-based vertices, duplicate edges allowed).
Output: one integer per graph, the size of a minimum vertex cover.

Two I/O modes: if /input holds .in files, each becomes /output/<name>.out;
otherwise stdin is read and answers go to stdout.  Stdlib only, deterministic.
"""

import os
import sys


def iter_bits(mask):
    """Yield the indices of the set bits in mask, ascending."""
    while mask:
        low = mask & -mask
        yield low.bit_length() - 1
        mask ^= low


def components(adj, n):
    """Split the graph into connected components.

    Returns a list of vertex lists.  Isolated vertices form size-1
    components and contribute nothing to a vertex cover.
    """
    unseen = (1 << n) - 1
    comps = []
    while unseen:
        seed = (unseen & -unseen).bit_length() - 1
        comp_mask = 0
        stack = [seed]
        unseen &= ~(1 << seed)
        while stack:
            v = stack.pop()
            comp_mask |= 1 << v
            fresh = adj[v] & unseen
            unseen &= ~fresh
            stack.extend(iter_bits(fresh))
        comps.append(list(iter_bits(comp_mask)))
    return comps


def local_adjacency(adj, verts):
    """Relabel a component's vertices to 0..k-1 and rebuild its masks."""
    pos = {v: i for i, v in enumerate(verts)}
    local = []
    for v in verts:
        mask = 0
        for u in iter_bits(adj[v]):
            j = pos.get(u)
            if j is not None:
                mask |= 1 << j
        local.append(mask)
    return local


def bipartite_cover(adj, n):
    """MVC size if the component is bipartite, else None.

    BFS 2-colouring; on success Koenig's theorem reduces the cover to a
    maximum matching, computed with Kuhn's augmenting-path search from
    the colour-0 side.
    """
    colour = [-1] * n
    colour[0] = 0
    queue = [0]
    head = 0
    while head < len(queue):
        v = queue[head]
        head += 1
        for u in iter_bits(adj[v]):
            if colour[u] == -1:
                colour[u] = colour[v] ^ 1
                queue.append(u)
            elif colour[u] == colour[v]:
                return None  # odd cycle: not bipartite

    match_of = [-1] * n  # colour-1 vertex -> matched colour-0 vertex
    seen_stamp = [0] * n
    stamp = 0

    def augment(v):
        for u in iter_bits(adj[v]):
            if seen_stamp[u] == stamp:
                continue
            seen_stamp[u] = stamp
            if match_of[u] == -1 or augment(match_of[u]):
                match_of[u] = v
                return True
        return False

    matching = 0
    for v in range(n):
        if colour[v] == 0:
            stamp += 1
            if augment(v):
                matching += 1
    return matching


def greedy_clique(comp_adj, n):
    """A strong incumbent clique size for the branch-and-bound.

    From every start vertex, repeatedly take the candidate with the most
    neighbours inside the remaining candidate set (ties: lowest index,
    so the result is deterministic).
    """
    best = 0
    for start in range(n):
        size = 1
        cand = comp_adj[start]
        while cand:
            pick = -1
            pick_deg = -1
            for v in iter_bits(cand):
                deg = (comp_adj[v] & cand).bit_count()
                if deg > pick_deg:
                    pick_deg = deg
                    pick = v
            size += 1
            cand &= comp_adj[pick]
        if size > best:
            best = size
    return best


def colour_sort(comp_adj, cand):
    """Greedy proper colouring of the candidate set.

    Returns (vertices, bounds) where bounds[i] is the colour number of
    vertices[i]; both are ordered so bounds are non-decreasing.  Any
    clique inside vertices[0..i] has at most bounds[i] vertices, which
    is the pruning bound used by the search.
    """
    vertices = []
    bounds = []
    uncoloured = cand
    colour = 0
    while uncoloured:
        colour += 1
        avail = uncoloured
        while avail:
            low = avail & -avail
            v = low.bit_length() - 1
            vertices.append(v)
            bounds.append(colour)
            uncoloured &= ~low
            # Only non-neighbours of v may still receive this colour.
            avail &= ~comp_adj[v]
            avail &= ~low
    return vertices, bounds


def max_clique_size(comp_adj, n):
    """Exact maximum clique size, Tomita-style branch-and-bound."""
    best = greedy_clique(comp_adj, n)

    def expand(cand, size):
        nonlocal best
        vertices, bounds = colour_sort(comp_adj, cand)
        # Walk from the largest bound down; once size + bound cannot
        # beat the incumbent, every earlier vertex is hopeless too.
        for i in range(len(vertices) - 1, -1, -1):
            if size + bounds[i] <= best:
                return
            v = vertices[i]
            branch = cand & comp_adj[v]
            if branch:
                expand(branch, size + 1)
            elif size + 1 > best:
                best = size + 1
            cand &= ~(1 << v)

    expand((1 << n) - 1, 0)
    return best


def component_cover(adj, n):
    """Minimum vertex cover size of one connected component (n >= 2)."""
    bip = bipartite_cover(adj, n)
    if bip is not None:
        return bip
    full = (1 << n) - 1
    complement = [full & ~adj[v] & ~(1 << v) for v in range(n)]
    alpha = max_clique_size(complement, n)
    return n - alpha


def solve_graph(n, edges):
    """Minimum vertex cover size of one graph given as an edge list."""
    if n <= 1:
        return 0
    adj = [0] * n
    for u, v in edges:
        if u == v:
            continue
        adj[u] |= 1 << v
        adj[v] |= 1 << u
    total = 0
    for verts in components(adj, n):
        if len(verts) == 1:
            continue  # isolated vertex: never needed in a cover
        local = local_adjacency(adj, verts)
        total += component_cover(local, len(verts))
    return total


def solve_text(text):
    """Parse the whole input text and return the list of answers."""
    nums = list(map(int, text.split()))
    if not nums:
        return []
    pos = 0
    t = nums[pos]
    pos += 1
    answers = []
    for _ in range(t):
        if pos + 1 >= len(nums):
            break
        n = nums[pos]
        m = nums[pos + 1]
        pos += 2
        edges = []
        for _ in range(m):
            if pos + 1 >= len(nums):
                break
            edges.append((nums[pos], nums[pos + 1]))
            pos += 2
        answers.append(solve_graph(n, edges))
    return answers


def main():
    in_dir = "/input"
    names = []
    if os.path.isdir(in_dir):
        names = sorted(f for f in os.listdir(in_dir) if f.endswith(".in"))
    if names:
        os.makedirs("/output", exist_ok=True)
        for name in names:
            with open(os.path.join(in_dir, name), "r") as fh:
                answers = solve_text(fh.read())
            out_path = os.path.join("/output", name[:-3] + ".out")
            with open(out_path, "w") as fh:
                fh.write("".join("%d\n" % a for a in answers))
            os.chmod(out_path, 0o644)
    else:
        answers = solve_text(sys.stdin.read())
        sys.stdout.write("".join("%d\n" % a for a in answers))


if __name__ == "__main__":
    main()
