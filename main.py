"""Minimum vertex cover size for a batch of small graphs (N <= 40).

Reads the single <id>.in file in MAKEFUN_INPUT_DIR (default /input) and
writes one answer per graph to <id>.out in MAKEFUN_OUTPUT_DIR
(default /output).

Method
------
Adjacency is kept as Python integer bitmasks, so neighbourhood
operations are single big-int ops.  Each graph is split into connected
components (isolated vertices never belong to a cover) while
two-colouring them:

* a bipartite component is answered by Koenig's theorem -- the minimum
  vertex cover equals a maximum matching, found with augmenting paths;
* any other component is solved through its complement: a minimum
  vertex cover is the complement of a maximum independent set, i.e. a
  maximum clique of the complement graph.  That is found by a
  branch-and-bound search whose upper bound is a greedy colouring of
  the candidate set (each colour class is a clique of the original
  graph, so it contributes at most one vertex to an independent set),
  seeded with a greedy independent set as the lower bound.  Sparse
  components with varied degrees are first renumbered by degree, which
  makes the colouring bound noticeably tighter there.
"""

import os

BIT = [1 << i for i in range(40)]


def max_matching(adj, left):
    """Size of a maximum matching; `left` lists one side's vertices."""
    match_r = [-1] * 40
    seen = [0] * 40
    stamp = 0

    def augment(u, mark):
        nbrs = adj[u]
        while nbrs:
            lsb = nbrs & -nbrs
            v = lsb.bit_length() - 1
            nbrs ^= lsb
            if seen[v] == mark:
                continue
            seen[v] = mark
            w = match_r[v]
            if w < 0 or augment(w, mark):
                match_r[v] = u
                return True
        return False

    size = 0
    for u in left:
        stamp += 1
        if augment(u, stamp):
            size += 1
    return size


def alpha_component(adj, comp):
    """Maximum independent set size of one non-bipartite component.

    `comp` is the component's vertex bitmask; adj holds original masks.
    Runs a maximum-clique branch and bound on the complement graph.
    """
    pairs = []  # (degree inside component, vertex)
    m = comp
    while m:
        lsb = m & -m
        v = lsb.bit_length() - 1
        m ^= lsb
        pairs.append(((adj[v] & comp).bit_count(), v))

    if sum(d for d, _ in pairs) <= 8 * len(pairs) and \
            len({d for d, _ in pairs}) > 2:
        # Renumber by increasing degree: the colouring below picks the
        # lowest-numbered candidate first, and low-degree vertices
        # first gives a tighter clique cover on sparse graphs.
        pairs.sort()
        pos = [0] * 40
        for i, (_, v) in enumerate(pairs):
            pos[v] = i
        nadj = [0] * len(pairs)
        for i, (_, v) in enumerate(pairs):
            nbrs = adj[v] & comp
            mask = 0
            while nbrs:
                lsb = nbrs & -nbrs
                mask |= BIT[pos[lsb.bit_length() - 1]]
                nbrs ^= lsb
            nadj[i] = mask
        adj = nadj
        comp = (1 << len(pairs)) - 1
        pairs = [(d, i) for i, (d, _) in enumerate(pairs)]

    # Complement adjacency restricted to the component.
    cadj = [0] * 40
    for _, v in pairs:
        cadj[v] = comp & ~adj[v] & ~BIT[v]

    # Greedy independent set, lowest degree first, as the lower bound.
    pairs.sort()
    blocked = 0
    best = 0
    for _, v in pairs:
        if not blocked & BIT[v]:
            best += 1
            blocked |= adj[v] | BIT[v]

    def expand(depth, cand, cadj=cadj, bit=BIT):
        nonlocal best
        # Greedy colouring of cand in the complement graph.  Colour
        # class k (1-based) is order[starts[k-1]:starts[k]].
        order = []
        starts = []
        uncoloured = cand
        while uncoloured:
            starts.append(len(order))
            avail = uncoloured
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                order.append(v)
                uncoloured ^= lsb
                avail &= ~(cadj[v] | lsb)
        # Branch from the highest colour class down; once a class's
        # colour bound cannot beat `best`, no earlier class can.
        end = len(order)
        for k in range(len(starts) - 1, -1, -1):
            if depth + k + 1 <= best:
                return
            for i in range(end - 1, starts[k] - 1, -1):
                v = order[i]
                new_cand = cand & cadj[v]
                if new_cand:
                    expand(depth + 1, new_cand)
                elif depth + 1 > best:
                    best = depth + 1
                cand &= ~bit[v]
            end = starts[k]

    expand(0, comp)
    return best


def cover_size(n, adj):
    """Minimum vertex cover size of one graph given by bitmask adjacency."""
    remaining = 0
    for v in range(n):
        if adj[v]:
            remaining |= BIT[v]
    answer = 0
    while remaining:
        # Grow one connected component level by level, two-colouring
        # it on the way to test bipartiteness.
        seed = remaining & -remaining
        comp = seed
        frontier = seed
        colour_a = seed
        colour_b = 0
        bipartite = True
        on_a = True
        while frontier:
            nbrs = 0
            f = frontier
            while f:
                lsb = f & -f
                nbrs |= adj[lsb.bit_length() - 1]
                f ^= lsb
            if bipartite:
                if nbrs & (colour_a if on_a else colour_b):
                    bipartite = False
                elif on_a:
                    colour_b |= nbrs & ~comp
                else:
                    colour_a |= nbrs & ~comp
            frontier = nbrs & ~comp
            comp |= frontier
            on_a = not on_a
        remaining &= ~comp
        if bipartite:
            # Koenig: cover = maximum matching.  Match from the
            # smaller side.
            side = colour_a if colour_a.bit_count() <= colour_b.bit_count() \
                else colour_b
            left = []
            while side:
                lsb = side & -side
                left.append(lsb.bit_length() - 1)
                side ^= lsb
            answer += max_matching(adj, left)
        else:
            answer += comp.bit_count() - alpha_component(adj, comp)
    return answer


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    with open(os.path.join(in_dir, name), "rb") as fh:
        ints = list(map(int, fh.read().split()))
    pos = 1
    answers = []
    bit = BIT
    for _ in range(ints[0]):
        n = ints[pos]
        m = ints[pos + 1]
        pos += 2
        adj = [0] * n
        seg = ints[pos:pos + 2 * m]
        pos += 2 * m
        for u, v in zip(seg[0::2], seg[1::2]):
            adj[u] |= bit[v]
            adj[v] |= bit[u]
        answers.append(str(cover_size(n, adj)))
    out_path = os.path.join(out_dir, name[:-3] + ".out")
    fd = os.open(out_path, os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o644)
    try:
        os.fchmod(fd, 0o644)
        os.write(fd, ("\n".join(answers) + "\n").encode())
    finally:
        os.close(fd)


if __name__ == "__main__":
    main()
