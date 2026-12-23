"""Finite checks for digons.tex. Run from the repository root with Python 3."""
from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations, product

from check_contacts import bits, components, graph, neighbor, solve


def is_path(adj, path):
    return len(set(path)) == len(path) and all(
        adj[v] >> w & 1 for v, w in zip(path, path[1:]))


def obstruction(k, h, pool):
    """Construct the example using separate pools and verify the forest."""
    n = 2 * k + h
    a, x, u = range(k), range(k, k+h), range(k+h, n)
    b, y, v = range(n, n+k), range(n+k, n+k+h), range(n+k+h, 2*n)
    edges = list(zip(a, b))
    for left, right in [(a, v), (x, v), (x, y), (u, y), (u, b)]:
        edges.extend(product(left, right))
    core = graph(2*n, edges)
    terms = [(1 << i) | (1 << j) for i, j in zip(a, b)]
    for group in (u, v):
        terms.extend([sum(1 << i for i in group)] * pool)
    for j, mask in enumerate(terms, 2*n):
        edges.extend((i, j) for i in bits(mask))
    adj = graph(2*n + len(terms), edges)
    pu = iter(range(2*n+k, 2*n+k+pool))
    pv = iter(range(2*n+k+pool, len(adj)))
    paths = []
    for i in range(k):
        prefix = [2*n+i, a[i], b[i], u[i]]
        if i < h:
            paths.append(prefix + [y[i], x[i], v[i], next(pv)])
        else:
            paths.append(prefix + [next(pu)])
            paths.append([next(pv), v[i], next(pv)])
    assert all(is_path(adj, path) and min(path[0], path[-1]) >= 2*n for path in paths)
    used = [i for path in paths for i in path]
    assert len(used) == len(set(used)) and set(range(2*n)) <= set(used)
    return core, terms


def threshold():
    k, h, pool = 3, 2, 7
    core, terms = obstruction(k, h, pool)
    n = len(core) // 2
    peak = max(9 * components(core, z)
               - 4 * (neighbor(core, z).bit_count() + sum(bool(t & z) for t in terms))
               for z in range(1 << len(core)))
    assert peak == 1
    assert solve(core, 0, tuple(terms))

    # Enumerate the choices of a_i and X on one side, including terminal
    # choices. U can always extend them by using distinct pool terminals.
    # The reflected side has the same distribution and an independent pool.
    hist = Counter()

    def choose(i, taken, fixed):
        if i == k + h:
            hist[fixed] += 1
            return
        available = core[i] | (1 << (2*n+i) if i < k else 0)
        for j, l in combinations(bits(available & ~taken), 2):
            forced = (j == n+i and l == 2*n+i)
            choose(i+1, taken | (1 << j) | (1 << l), fixed | (int(forced) << i))

    choose(0, 0, 0)
    cycles = Counter()
    for mask, freq in hist.items():
        for other, count in hist.items():
            cycles[(mask & other).bit_count()] += freq * count
    assert min(cycles) == 1
    print('Threshold: cuts', 1 << len(core), 'peak', peak,
          'restricted choice pairs by loop count', sorted(cycles.items()))
    for m in range(1, 11):
        obstruction(5*m, 3*m, 39*m)


def local_cycles():
    paths = {
        2: [((0, 3), (1, 2), [4, 1, 2, 0, 3, 5])],
        3: [((0, 4), (1, 3), [6, 1, 3, 0, 4, 7, 2, 5, 8]),
            ((0, 4), (1, 5), [6, 3, 0, 4, 1, 5, 2, 7]),
            ((0, 5), (1, 3), [6, 3, 1, 4, 7, 2, 5, 0, 8])],
    }
    for p in (1, 2, 3):
        base = [(i, p+i) for i in range(p)]
        ts = [(1 << (i+p)) | (1 << ((i+1) % p)) for i in range(p)]
        incidences = [(j, 2*p+i) for i, t in enumerate(ts) for j in bits(t)]
        for e1, e2, path in paths.get(p, []):
            assert is_path(graph(3*p, base + [e1, e2] + incidences), path)
            assert min(path[0], path[-1]) >= 2*p
            assert set(range(2*p)) <= set(path)
        extras = [(i, p+j) for i in range(p) for j in range(p) if j != i]
        scores = Counter()
        for mask in range(1 << len(extras)):
            core = graph(2*p, base + [extras[i] for i in bits(mask)])
            if solve(core, 0, tuple(ts)):
                continue
            score = max(9 * components(core, z) - 4 * (neighbor(core, z).bit_count()
                        + sum(bool(z & t) for t in ts)) for z in range(1, 1 << (2*p)))
            assert score >= 4
            scores[score] += 1
        print('Pairs', p, 'mandatory by local score', sorted(scores.items()))


@lru_cache(None)
def partitions(mask):
    """Set partitions with the block containing the first vertex listed first."""
    if not mask:
        return ((),)
    first = mask & -mask
    rest = mask ^ first
    sub = rest
    out = []
    while True:
        out.extend((first | sub,) + rem for rem in partitions(rest ^ sub))
        if not sub:
            return tuple(out)
        sub = (sub-1) & rest


def group_test(a, b, general=False):
    """All bipartite edges, independent group partitions and required subfamilies."""
    n = a+b
    edges = (list(combinations(range(n), 2)) if general else
             list(product(range(a), range(a, n))))
    cases = success = 0
    for mask in range(1 << len(edges)):
        adj = graph(n, [edges[i] for i in bits(mask)])
        nbr = [0]
        for row in adj:
            nbr += [s | row for s in nbr]
        if general:
            def two_color(s):
                color = {}
                for start in bits(s):
                    if start in color:
                        continue
                    color[start] = 0
                    stack = [start]
                    while stack:
                        t = stack.pop()
                        for j in bits(adj[t] & s):
                            if j in color and color[j] == color[t]:
                                return False
                            if j not in color:
                                color[j] = 1 - color[t]
                                stack.append(j)
                return True
            if two_color((1 << n)-1):
                continue
            allowed = {s for s in range(1 << n) if two_color(s)}
        # All vertex sets covered exactly by some matching.
        covered = {0}
        for i in bits(mask):
            v, w = edges[i]
            edge = (1 << v) | (1 << w)
            covered |= {s | edge for s in covered if not s & edge}
        for groups in partitions((1 << n)-1):
            if any(nbr[g] & g for g in groups):
                continue
            unions = [0]
            for g in groups:
                unions += [s | g for s in unions]
            bad = [i for i, s in enumerate(unions)
                   if not nbr[s] & s and nbr[s].bit_count() < i.bit_count()]
            hits = {sum(1 << j for j, g in enumerate(groups) if g & s) for s in covered}
            for required in range(len(unions)):
                if general and unions[required] not in allowed:
                    continue
                prediction = not any(i & required == i for i in bad)
                feasible = any(s & required == required for s in hits)
                assert prediction == feasible, (adj, groups, required)
                cases += 1
                success += feasible
    print('Nonbipartite' if general else 'Parts', n if general else (a, b), 'group instances', cases, 'feasible', success)


def coupled(groups, left, outside):
    """All cross-group bipartite edges, outside contacts and directed options."""
    n = sum(map(len, groups))
    count = len(groups)
    owner = {u: i for i, g in enumerate(groups) for u in g}
    edges = [(u, v) for u, v in combinations(range(n), 2)
             if owner[u] != owner[v] and (u in left) != (v in left)]
    edges += list(product(range(n), range(n, n+outside)))
    arrows = [(i, j) for i in range(count) for j in range(count) if i != j]
    all_groups = (1 << count)-1
    vertices = [sum(1 << u for i in bits(s) for u in groups[i])
                for s in range(1 << count)]
    totals = Counter()
    for mask in range(1 << len(edges)):
        adj = graph(n+outside, [edges[i] for i in bits(mask)])
        constraints = []
        for s, vs in enumerate(vertices):
            nbr = 0
            for u in bits(vs):
                nbr |= adj[u]
            if not nbr & vs and nbr.bit_count() < s.bit_count():
                constraints.append((s, s.bit_count()-nbr.bit_count()))

        covered = {0}
        for j in bits(mask):
            u, v = edges[j]
            pair = (1 << u) | (1 << v)
            covered |= {s | pair for s in covered if not s & pair}
        remainders = {all_groups ^ sum(1 << i for i, g in enumerate(groups)
                                       if any(s >> u & 1 for u in g)) for s in covered}
        for choices in range(1 << len(arrows)):
            links = [0] * count
            for j in bits(choices):
                x, y = arrows[j]
                links[x] |= 1 << y

            def enough(s, d):
                options = 0
                for i in bits(s):
                    options |= links[i]
                return (options & ~s).bit_count() >= d

            def routes(rest, used):
                # Add each arrow after its target has a route out.
                if not rest:
                    return True
                return any(routes(rest ^ (1 << i), used | (1 << target))
                           for i in bits(rest)
                           for target in bits(links[i] & ~rest & ~used))

            prediction = all(enough(s, d) for s, d in constraints)
            result = any(routes(r, 0) for r in remainders)
            assert not prediction or result, (mask, choices)
            totals[prediction, result] += 1
    print('Coupled sizes', list(map(len, groups)), 'outside', outside,
          'tested', sum(totals.values()), 'sufficient condition met', totals[True, True])


def switching(p):
    """Test all permutations and distinct receivers, up to relabelling exits."""
    senders = range(2*p)
    terminals = range(2*p, 3*p)
    cases = steps = longest = 0

    def run(original, target):
        adj = [set() for _ in range(5*p)]

        def link(a, b):
            assert b not in adj[a] and a != b
            adj[a].add(b)
            adj[b].add(a)

        def cut(a, b):
            adj[a].remove(b)
            adj[b].remove(a)

        def reach(a, avoid=None):
            seen, todo = {avoid, a}, [a]
            while todo:
                for b in adj[todo.pop()]:
                    if b not in seen:
                        seen.add(b)
                        todo.append(b)
            seen.remove(avoid)
            return seen

        for i in range(p):
            link(i, p+i)
        for i, t in enumerate(original):
            link(i, t)
        switched = set()
        x = None
        previous = p+1
        while True:
            assert all(len(adj[i]) == 2-(i == x) for i in senders)
            assert all(len(s) <= 2 for s in adj)
            assert all(target[i] in adj[i] for i in switched)
            unseen = set(range(3*p))
            cycles = []
            while unseen:
                part = reach(min(unseen))
                unseen -= part
                assert sum(i >= 3*p for i in part) <= int(x not in part)
                if all(len(adj[i]) == 2 for i in part):
                    cycles.append(part)
            assert len(cycles) <= previous
            previous = len(cycles)
            if x is None:
                if not cycles:
                    return len(switched)
                x = min((cycles[0] & set(senders)) - switched)
                cut(x, original[x])
                previous -= 1
            assert x not in switched and max(reach(x)) < 3*p
            u = target[x]
            y = None
            if u in reach(x):
                y = next(i for i in sorted(adj[u]) if x in reach(i, u))
            elif len(adj[u]) == 2:
                y = next(i for i in sorted(adj[u]) if max(reach(i, u)) < 3*p)
            if y is not None:
                assert y not in switched and original[y] == u
                cut(u, y)
            link(x, u)
            switched.add(x)
            x = y

    for perm in permutations(terminals):
        original = tuple(terminals) + perm
        for k in range(p+1):
            for chosen in combinations(senders, k):
                for used in permutations(terminals, k):
                    target = [3*p+i for i in senders]
                    for i, t in zip(chosen, used):
                        target[i] = t
                    size = run(original, target)
                    longest = max(longest, size)
                    steps += size
                    cases += 1
    print('Switching', p, 'pairs', cases, 'cases', steps, 'steps, maximum', longest)


def maximum_test():
    """All K on 3 + 3 vertices, with every internal degree-two subgraph.

    Missing incidences are completed by distinct private terminals.
    Compare every maximal matching that the subgraph contains.
    """
    edges = list(product(range(3), range(3, 6)))
    vertices = (1 << 6)-1
    matchings = []
    covers = {}
    for mask in range(1 << 9):
        adj = graph(6, [edges[i] for i in bits(mask)])
        degree = max(row.bit_count() for row in adj)
        if degree <= 1:
            used = sum(1 << i for i, row in enumerate(adj) if row)
            matchings.append((mask, used))
        if degree <= 2:
            cyclic = 0
            for v in range(6):
                part = 1 << v
                while neighbor(adj, part):
                    part |= neighbor(adj, part)
                if all(adj[i].bit_count() == 2 for i in bits(part)):
                    cyclic |= part
            covers[mask] = cyclic
    counts = Counter()
    for core in range(1 << 9):
        available = [(m, u) for m, u in matchings if not m & ~core]
        high = max(m.bit_count() for m, u in available)
        for m, u in available:
            if any(m != f and m & f == m for f, _ in available):
                continue
            maximum = m.bit_count() == high
            unique = sum(w == u for _, w in available) == 1
            for f, cyclic in covers.items():
                if f & ~core or m & f != m:
                    continue
                missed = cyclic & (vertices ^ u)
                if maximum:
                    assert not missed
                    assert not unique or not cyclic
                counts[maximum, bool(missed)] += 1
    assert counts[False, True]
    print('Maximal matching tests by (maximum, cycle hits missed vertex)', sorted(counts.items()))


if __name__ == '__main__':
    threshold()
    maximum_test()
    local_cycles()
    group_test(2, 3)
    group_test(3, 3)
    group_test(5, 0, True)
    coupled([(0, 1), (2,), (3,)], {0, 2}, 1)
    coupled([(0,), (1,), (2,), (3,)], {0, 1}, 0)
    for pairs in range(1, 5):
        switching(pairs)
