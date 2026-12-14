"""Exact minimum vertex cover for small graphs (N <= 40, T <= 64).

Component split first; bipartite components are solved exactly with
Koenig's theorem (maximum matching), and every other component is
solved through its complement as an exact maximum clique with
Tomita-style greedy coloring branch-and-bound.  Python standard
library only, no network.  Reads /input/<id>.in files and writes
/output/<id>.out files when present, otherwise stdin to stdout.
"""

import os
import sys
from collections import deque


def bits(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def read_graphs(data):
    values = list(map(int, data.split()))
    if not values:
        return []

    pos = 0
    total = values[pos]
    pos += 1
    graphs = []

    for _ in range(total):
        n, m = values[pos], values[pos + 1]
        pos += 2

        adj = [0] * n

        for _ in range(m):
            u, v = values[pos], values[pos + 1]
            pos += 2

            if u != v:
                adj[u] |= 1 << v
                adj[v] |= 1 << u

        graphs.append(adj)

    return graphs


def components(adj):
    n = len(adj)
    remaining = (1 << n) - 1
    result = []

    while remaining:
        seed_bit = remaining & -remaining
        seed = seed_bit.bit_length() - 1

        component = 0
        stack = [seed]
        remaining &= ~seed_bit

        while stack:
            v = stack.pop()
            component |= 1 << v

            neighbors = adj[v] & remaining
            while neighbors:
                bit = neighbors & -neighbors
                u = bit.bit_length() - 1

                remaining &= ~bit
                stack.append(u)
                neighbors ^= bit

        result.append(component)

    return result


def make_local(adj, component):
    vertices = list(bits(component))
    index = {v: i for i, v in enumerate(vertices)}
    local_adj = [0] * len(vertices)

    for i, v in enumerate(vertices):
        mask = 0
        for u in bits(adj[v] & component):
            mask |= 1 << index[u]
        local_adj[i] = mask

    return local_adj


def bipartite_matching(adj):
    """
    Return maximum matching size if adj is bipartite.
    Return None otherwise.
    """
    n = len(adj)
    color = [-1] * n

    for start in range(n):
        if color[start] != -1:
            continue

        color[start] = 0
        queue = deque([start])

        while queue:
            v = queue.popleft()

            for u in bits(adj[v]):
                if color[u] == -1:
                    color[u] = color[v] ^ 1
                    queue.append(u)
                elif color[u] == color[v]:
                    return None

    match_to_left = [-1] * n

    def augment(v, seen):
        for u in bits(adj[v]):
            if seen[u]:
                continue

            seen[u] = True

            if match_to_left[u] == -1 or augment(match_to_left[u], seen):
                match_to_left[u] = v
                return True

        return False

    matching = 0

    for v in range(n):
        if color[v] == 0:
            seen = [False] * n
            if augment(v, seen):
                matching += 1

    return matching


def greedy_clique_lower_bound(adj, full):
    """
    Find a valid clique as an initial lower bound.
    Try every starting vertex; deterministic tie-breaking.
    """
    best = 0

    for start in bits(full):
        clique_size = 1
        candidates = adj[start]

        while candidates:
            best_v = -1
            best_degree = -1

            for v in bits(candidates):
                degree = (adj[v] & candidates).bit_count()
                if degree > best_degree:
                    best_degree = degree
                    best_v = v

            clique_size += 1
            candidates &= adj[best_v]

        if clique_size > best:
            best = clique_size

    return best


def greedy_color_sort(adj, candidates):
    """
    Greedy proper coloring of the candidate graph.
    Returned colors are nondecreasing in vertex order.
    """
    order = []
    bounds = []
    remaining = candidates
    color = 0

    while remaining:
        color += 1
        available = remaining

        while available:
            best_v = -1
            best_degree = -1

            for v in bits(available):
                degree = (adj[v] & available).bit_count()
                if degree > best_degree:
                    best_degree = degree
                    best_v = v

            bit = 1 << best_v

            order.append(best_v)
            bounds.append(color)

            remaining &= ~bit
            available &= ~bit
            available &= ~adj[best_v]

    return order, bounds


def maximum_clique_size(adj):
    """
    Exact maximum clique using Tomita-style
    greedy coloring branch-and-bound.
    """
    n = len(adj)
    full = (1 << n) - 1

    best = greedy_clique_lower_bound(adj, full)

    def expand(candidates, size):
        nonlocal best

        order, bounds = greedy_color_sort(adj, candidates)

        for i in range(len(order) - 1, -1, -1):
            if size + bounds[i] <= best:
                return

            v = order[i]
            new_candidates = candidates & adj[v]

            if new_candidates:
                expand(new_candidates, size + 1)
            elif size + 1 > best:
                best = size + 1

            candidates &= ~(1 << v)

    expand(full, 0)
    return best


def minimum_vertex_cover(adj):
    total = 0

    for component in components(adj):
        if component & (component - 1) == 0:
            continue

        local = make_local(adj, component)

        matching = bipartite_matching(local)
        if matching is not None:
            total += matching
            continue

        n = len(local)
        full = (1 << n) - 1

        complement = [
            full & ~local[v] & ~(1 << v)
            for v in range(n)
        ]

        alpha = maximum_clique_size(complement)
        total += n - alpha

    return total


def solve(data):
    result = "\n".join(
        str(minimum_vertex_cover(adj))
        for adj in read_graphs(data)
    )
    if result:
        result += "\n"
    return result


def main():
    input_dir = "/input"
    output_dir = "/output"

    files = []
    if os.path.isdir(input_dir):
        files = sorted(
            name
            for name in os.listdir(input_dir)
            if name.endswith(".in")
        )

    if files:
        os.makedirs(output_dir, exist_ok=True)

        for name in files:
            input_path = os.path.join(input_dir, name)
            output_path = os.path.join(
                output_dir,
                name[:-3] + ".out",
            )

            with open(input_path, "r", encoding="utf-8") as file:
                data = file.read()

            result = solve(data)

            with open(
                output_path,
                "w",
                encoding="utf-8",
                newline="\n",
            ) as file:
                file.write(result)

            os.chmod(output_path, 0o644)

    else:
        sys.stdout.write(solve(sys.stdin.read()))


if __name__ == "__main__":
    main()
