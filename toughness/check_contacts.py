"""Finite checks for contacts.tex. Run from the repository root with Python 3."""
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product


def bits(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def graph(n, edges):
    adj = [0] * n
    for u, v in edges:
        adj[u] |= 1 << v
        adj[v] |= 1 << u
    return tuple(adj)


def neighbor(adj, mask):
    out = 0
    for u in bits(mask):
        out |= adj[u]
    return out & ~mask


def components(adj, mask):
    count = 0
    while mask:
        count += 1
        seen = mask & -mask
        while True:
            new = neighbor(adj, seen) & mask
            if not new:
                break
            seen |= new
        mask ^= seen
    return count


@lru_cache(512)
def tests(core, boundary, weak=False):
    # Minimum numbers of terminals that must touch each tested set.
    req = []
    for mask in range(1, 1 << len(core)):
        score = 9 * components(core, mask) - 4 * neighbor(core, mask).bit_count()
        score -= 4 * (mask & boundary).bit_count()
        if weak:
            score = 2*components(core, mask) - neighbor(core, mask).bit_count()
            score -= (mask & boundary).bit_count()
            if score > 0:
                req.append((mask, score))
        elif score > 1:
            req.append((mask, (score + 2) // 4))
    return sorted(req, key=lambda entry: -entry[1])


def passes(req, terminals):
    for mask, count in req:
        if sum(bool(t & mask) for t in terminals) < count:
            return False
    return True


def solve(core, boundary, terminals):
    """Exact cover by simple paths with ends outside Z. A singleton requires L."""
    k = len(core)
    adj = list(core) + list(terminals)
    for i, t in enumerate(terminals, k):
        for j in bits(t):
            adj[j] |= 1 << i
    end = boundary | (((1 << len(terminals)) - 1) << k)
    must = (1 << k) - 1

    @lru_cache(None)
    def cover(rest):
        if not rest & must:
            return True
        return any(extend(rest, 1 << s, s) for s in bits(rest & end))

    @lru_cache(None)
    def extend(rest, used, v):
        fixed = (rest & must) & -(rest & must)
        if used & fixed and used & (used - 1) and end >> v & 1:
            if cover(rest ^ used):
                return True
        return any(extend(rest, used | (1 << w), w)
                   for w in bits(adj[v] & rest & ~used))

    return cover((1 << len(adj)) - 1)


def all_graphs(n):
    edges = list(combinations(range(n), 2))
    for mask in range(1 << len(edges)):
        yield [edges[e] for e in bits(mask)]


def private_cases():
    # Every labeled boundary graph and nonempty entrance set for these sizes.
    for sizes in [((1,), (1,)), ((2,), (1,)), ((2,), (2,)),
                  ((1, 1), (1,)), ((1,), (1,), (1,)), ((3,),),
                  ((1, 2),)]:
        b = len(sizes)
        fixed, choices = [], []
        k = b
        for i, petals in enumerate(sizes):
            for size in petals:
                fixed.extend(combinations(range(k, k + size), 2))
                choices.append([[(i, k + j) for j in bits(mask)]
                                for mask in range(1, 1 << size)])
                k += size
        for edges in all_graphs(b):
            for entry in product(*choices):
                core = graph(k, edges + fixed + sum(entry, []))
                for terminals in combinations_with_replacement(range(1 << k), 3):
                    yield core, 0, terminals


def mixed_cases():
    # One triangle, two boundary vertices, two terminals. Terminal lists
    # unordered. Edges among terminals are immaterial.
    n = 5
    boundary = 24
    for edges in all_graphs(2):
        for contacts in product(range(8), repeat=2):
            core = graph(n, list(combinations(range(3), 2))
                         + [(i + 3, j + 3) for i, j in edges]
                         + [(i + 3, j) for i, c in enumerate(contacts)
                            for j in bits(c)])
            for terminals in combinations_with_replacement(range(32), 2):
                yield core, boundary, terminals


def check_family(cases, weak=False):
    checked = accepted = 0
    for core, boundary, terminals in cases:
        checked += 1
        if passes(tests(core, boundary, weak), terminals):
            accepted += 1
            assert solve(core, boundary, terminals), (core, boundary, terminals)
    return checked, accepted


def local_split():
    # Prescribe r-1 distinct contacts, an isolation at contact r-1, and
    # one additional edge. Check for a cover with all exterior degrees >=1.
    count = 0
    for n in range(3, 9):
        for r in range(3, n + 1, 2):
            for i in range(r):
                for j in range(n):
                    if i == j:
                        continue
                    # The branch with two free contacts may use the
                    # additional edge at any earlier exterior vertex.
                    edges = list(combinations(range(n), 2))
                    edges.extend((n + v, v) for v in range(r))
                    edges.append((n + i, j))
                    assert solve(graph(n + r, edges), ((1 << r) - 1) << n, ())
                    count += 1
    return count


def forced_splits():
    for n, contacts in [(4, (1, 6, 10)), (5, (1, 6, 10, 18))]:
        k = n + len(contacts)
        edges = list(combinations(range(n), 2))
        edges += [(n + i, j) for i, mask in enumerate(contacts) for j in bits(mask)]
        core = graph(k, edges)
        terminals = tuple(1 << j for j in range(n, k)) + ((1 << n) - 1,)
        assert passes(tests(core, 0), terminals) and solve(core, 0, terminals)

        def score(mask):
            nbr = neighbor(core, mask).bit_count()
            nbr += sum(bool(t & mask) for t in terminals)
            return 9 * components(core, mask) - 4 * nbr

        assert max(map(score, range(1 << k))) == 1
        if n == 4:
            values = [max(score((i << n) | j) for j in range(1, 1 << n))
                      for i in range(8)]
            assert values == [-7, -2, -6, -1, -6, -1, -1, -1]
    return 2


def rotations():
    # A recorded path alternates a terminal and a boundary vertex.
    # Check every suffix reversal, including the edge in the prefix.
    count = 0
    for n in range(2, 65):
        path = list(range(2 * n))
        edges = {tuple(sorted(e)) for e in zip(path, path[1:])}
        for i in range(n-1):
            pivot = 2*i
            rotated = path[:pivot+1] + path[pivot+1:][::-1]
            assert all((a % 2) == (b % 2) for a, b in zip(path, rotated))
            assert rotated[-1] == pivot + 1
            new = {tuple(sorted(e)) for e in zip(rotated, rotated[1:])}
            assert edges - new == {(pivot, pivot + 1)}
            assert new - edges == {(pivot, 2*n - 1)}
            count += 1
    return count


def shared_cases():
    # Three vertices of B matched to three terminals away from Z.
    # A triangle on Z, up to permutation of its vertices.
    for triples in combinations_with_replacement(range(8), 3):
        cross = [(i, 3+j) for i, mask in enumerate(triples) for j in bits(mask)]
        for edges in all_graphs(3):
            core = graph(6, list(combinations(range(3), 2)) + cross +
                         [(3+i, 3+j) for i, j in edges])
            lists = [[mask << 3 for mask in range(1, 8) if mask >> i & 1]
                     for i in range(3)]
            for terminals in product(*lists):
                yield core, 0, terminals


def two_cliques():
    # One triangle and one edge. Three vertices in B, one terminal.
    # Enumerate up to permutations within the two cliques by sorting
    # their lists in W, and all eight graphs on B.
    for triples in combinations_with_replacement(range(16), 3):
        for pairs in combinations_with_replacement(range(16), 2):
            masks = triples + pairs
            terminal = (sum(1 << i for i, v in enumerate(masks) if v & 8),)
            contacts = [(i, j+5) for i, v in enumerate(masks) for j in bits(v & 7)]
            fixed = list(combinations(range(3), 2)) + [(3, 4)] + contacts
            for edges in all_graphs(3):
                core = graph(8, fixed + [(i+5, j+5) for i, j in edges])
                yield core, 224, terminal


def two_test():
    # Avoid caching 887,808 arrays of cuts. Rejecting a cut is needed
    # only for graphs without a cover.
    count = failed = 0
    for core, boundary, terminals in two_cliques():
        count += 1
        if not solve(core, boundary, terminals):
            failed += 1
            assert not passes(tests.__wrapped__(core, boundary, True), terminals)
    return count, failed


if __name__ == "__main__":
    print("forced splits", forced_splits(), flush=True)
    print("rotations", rotations(), flush=True)
    print("local splits", local_split(), flush=True)
    print("mixed (total, passing)", check_family(mixed_cases()), flush=True)
    print("mixed weak (total, passing)", check_family(mixed_cases(), True), flush=True)
    print("private (total, passing)", check_family(private_cases()), flush=True)
    print("shared weak (total, passing)", check_family(shared_cases(), True), flush=True)
    print("two cliques (total, infeasible)", two_test(), flush=True)
