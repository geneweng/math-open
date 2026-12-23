"""Exhaustive cut and extension checks for the sharp six-block example."""
from functools import lru_cache
from itertools import combinations

# Blocks 0 and 1 are x,w and z,y.  Blocks 2,...,5 are ordinary
# pairs.  Block 6 is the two hubs. Three more blocks supply the
# additional neighbors of w,z, leaving the square terminal-free.
n = 10
x, w, z, y, u, v = 0, n, 1, n+1, 6, n+6
ordinary = {2, 3, 4, 5, n+2, n+3, n+4, n+5}
d = set(range(2*n))
core = ordinary | {x, y}
matching = [(i, i+n) for i in range(n)]
pool = list(range(20, 27))
outside = [u, v] + [i for i in d if i % n >= 7]
private = {a: list(range(27+24*i, 27+24*(i+1))) for i, a in enumerate(outside)}
edges = [(x, y), (z, w), (x, v), (y, u)]
edges += [(a, w) for a in range(7, n)] + [(z, a+n) for a in range(7, n)]
edges += [(a, b) for a in ordinary for b in pool + [v if a < n else u]]
edges += [(a, t) for a in outside for t in private[a]]


def union(rows, group):
    return set().union(*(rows[i] for i in group))


def adj(edge_list):
    rows = {i: set() for i in d}
    for a, b in edge_list:
        rows[a].add(b)
        if b in d:
            rows[b].add(a)
    return rows


def check():
    g = adj(edges + matching)
    h = adj(edges[1:])
    assert all(g[a] <= d and len(g[a]) >= 3 for a in (x,y,z,w))
    worst = 0
    witnesses = []
    for k in range(1, len(d)+1):
        for group in combinations(d, k):
            s = set(group)
            todo = set(s)
            c = 0
            while todo:
                c += 1
                part = {todo.pop()}
                while part:
                    new = g[part.pop()] & todo
                    part.update(new)
                    todo -= new
            score = 9*c-4*len(union(g, s)-s)
            assert score <= 1, (s, score)
            worst = max(worst, score)
            r = union(h, s)
            if r.isdisjoint(s) and len(r) < k:
                witnesses.append(s)
    assert witnesses == [core], witnesses
    assert len({a % n for a in core}) == 6
    print("nonempty subsets", 2**len(d)-1, "maximum score", worst)
    print("unique witness", sorted(core), "neighbors", sorted(union(h, core)))


def extension(omit):
    h = adj(edges[int(omit):])
    # Private terminals occur at only one vertex, so one copy suffices.
    for a in outside:
        h[a].difference_update(private[a][1:])

    @lru_cache(None)
    def search(left, used):
        if not left:
            return ()
        a = min(left, key=lambda a: (len(h[a]), a))
        for b in sorted(h[a] - used):
            if b in d and b not in left:
                continue
            rest = search(left-{a, b}, used | ({b} if b not in d else set()))
            if rest is not None:
                return ((a, b),) + rest
        return None

    return search(frozenset(d), frozenset())


def displayed_forest():
    g = adj(edges + matching)
    sequences = [[17, 7, w, x, y, z, 18, 8], [2, 12, u, v, 3, 13],
                 [4, 14], [5, 15], [9, 19]]
    assert sorted(a for p in sequences for a in p) == sorted(d)
    free = iter(pool)
    def terminal(a):
        return private[a][0] if a in private else next(free)
    paths = [[terminal(p[0]), *p, terminal(p[-1])] for p in sequences]
    assert len({t for p in paths for t in (p[0], p[-1])}) == 2*len(paths)
    used = set()
    for p in paths:
        for a, b in zip(p, p[1:]):
            assert (a in d and b in g[a]) or (b in d and a in g[b])
            used.add(tuple(sorted((a, b))))
    assert set(matching) <= used and (x, y) in used and (z, w) not in used
    print("displayed acyclic extension verified")


if __name__ == "__main__":
    displayed_forest()
    check()
    allowed = extension(False)
    assert allowed is not None and extension(True) is None
    print("completion with edge", allowed)
    print("completion without edge", None)
