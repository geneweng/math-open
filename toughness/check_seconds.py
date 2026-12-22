"""Independent finite checks for seconds.tex. Run python3 toughness/check_seconds.py."""
from functools import lru_cache
from itertools import chain, combinations, combinations_with_replacement, product

from check_contacts import all_graphs, bits, graph, passes, solve, tests


def allocations(n, demand, limit):
    for a in product(range(limit + 1), repeat=n):
        if sum(a) == demand:
            yield a


@lru_cache(None)
def placements(orders, needs, lists):
    """All possible matched contact counts using every listed branch."""
    caps = tuple(2 if n == 1 and h == 2 else 1
                 for n, h in zip(orders, needs) for _ in range(n))
    centers = tuple(i for i, n in enumerate(orders) for _ in range(n))
    out = set()

    def visit(j, used, loads):
        if j == len(lists):
            out.add(used)
            return
        for pos in bits(lists[j]):
            k = centers[pos]
            if used[pos] < caps[pos] and loads[k] < needs[k]:
                visit(j+1, used[:pos] + (used[pos]+1,) + used[pos+1:],
                      loads[:k] + (loads[k]+1,) + loads[k+1:])

    visit(0, (0,)*sum(orders), (0,)*len(orders))
    return out


def accepts(orders, needs, used, slots):
    start = 0
    for n, h in zip(orders, needs):
        a = used[start:start+n]
        t = slots[start:start+n]
        start += n
        missing = h - sum(a)
        if missing == 2 and sum(t) < 3:
            return False
        if missing == 1:
            if not any(x and (not y or n == 1) for x, y in zip(t, a)):
                return False
    return True


def rounding():
    # Each branch can supply zero, one or two units, independently.
    count = special = 0
    for orders, needs in [((2, 2), (2, 2)), ((3, 1), (2, 2)),
                          ((3, 1), (2, 1)), ((2, 2), (2, 1)),
                          ((2, 1, 1), (2, 1, 2))]:
        size = sum(orders)
        limits = [tuple(allocations(n, 2*h, 4 if n == 1 else 2))
                  for n, h in zip(orders, needs)]
        full = [tuple(chain.from_iterable(a)) for a in product(*limits)]
        for m in range(4):
            for lists in combinations_with_replacement(range(1, 1 << size), m):
                options = placements(orders, needs, lists)
                if not options:
                    continue
                left = set(full)
                for neighbors in lists:
                    for _ in range(2):
                        left |= {s[:i] + (s[i]-1,) + s[i+1:]
                                 for s in left for i in bits(neighbors) if s[i]}
                for slots in left:
                    count += 1
                    if sum(t > 0 for t in slots[:orders[0]]) == 1:
                        special += 1
                    assert any(accepts(orders, needs, a, slots) for a in options), (
                        orders, needs, lists, slots)
    return count, special


def graphs():
    # Each boundary vertex owns a K2. Terminals cannot see the boundary.
    # Vary every list, allowing empty lists and repeated terminal neighborhoods.
    seen = passed = 0
    for m, orders, nt in [(1, (2,), 4), (1, (1, 1), 6), (2, (1,), 5)]:
        n = 3*m + sum(orders)
        edges = []
        for b in range(m):
            edges.extend(combinations((b, m+2*b, m+2*b+1), 2))
        start = 3*m
        for order in orders:
            edges.extend(combinations(range(start, start+order), 2))
            start += order
        for lists in product(range(1 << sum(orders)), repeat=m):
            core = graph(n, edges + [(b, 3*m+j) for b, l in enumerate(lists)
                                     for j in bits(l)])
            checks = tests(core, 0)
            for ts in combinations_with_replacement(range(0, 1 << n, 1 << m), nt):
                seen += 1
                if passes(checks, ts):
                    passed += 1
                    assert solve(core, 0, ts), (core, ts)
    return seen, passed


def check_rank():
    """Check the rank estimate for every four-branch transversal system."""
    n = 4
    universe = (1 << n) - 1
    families = set()
    for lists in combinations_with_replacement(range(1 << n), 3):
        sets = {0}
        for mask in lists:
            sets |= {x | (1 << i) for x in sets for i in bits(mask & ~x)}
        rank = max(x.bit_count() for x in sets)
        families.add(tuple(sorted(x for x in sets if x.bit_count() == rank)))
    count = cases = 0
    for edges in all_graphs(n):
        adj = graph(n, edges)
        matchings = {0}
        for u, v in edges:
            edge = (1 << u) | (1 << v)
            matchings |= {x | edge for x in matchings if not x & edge}
        for family in families:
            # It suffices that the matching is inclusion-maximal.
            for m in matchings:
                valid = [x for x in family if not m & x]
                if not valid:
                    continue
                free = [universe ^ (x | m) for x in valid]
                if any(f & adj[i] for f in free for i in bits(f)):
                    continue
                cases += 1
                w = 0
                for f in free:
                    w |= f
                isolated = sum(1 << i for i in bits(w) if not w & adj[i])
                x = w
                while True:
                    count += 1
                    lhs = max((x & y).bit_count() for y in valid)
                    rhs = max((x & isolated & y).bit_count() for y in valid)
                    assert 2 * (lhs-rhs) >= (x & ~isolated).bit_count()
                    if not x:
                        break
                    x = (x-1) & w
    return len(families), cases, count


def one_entrance():
    """One K4 center and three mandatory branches with pendant private vertices."""
    tested = valid = 0
    # Vertices 0..2 are boundary, 3..5 are their leaves, 6..9 the center.
    for lists in combinations_with_replacement(range(1, 16), 3):
        core = graph(10, [(i, 3+i) for i in range(3)] +
                     list(combinations(range(6, 10), 2)) +
                     [(i, 6+j) for i, mask in enumerate(lists) for j in bits(mask)])
        req = tests(core, 0)
        # No terminal at the center, six terminals on the leaves.
        for ts in combinations_with_replacement(range(0, 64, 8), 6):
            tested += 1
            if passes(req, ts):
                valid += 1
                assert solve(core, 0, ts), (core, ts)
    return tested, valid


def shared_terminals():
    """Bipartitions of sizes two and three, five terminals, two to four shared."""
    counts = [0] * 6
    by_shared = []
    for ts in combinations_with_replacement(range(32), 5):
        shared = sum(bool(x & 3 and x & 28) for x in ts)
        if shared in (2, 3, 4):
            by_shared.append((ts, shared))
    for code in range(64):
        core = graph(5, [(i // 3, 2 + i % 3) for i in bits(code)])
        req = tests(core, 0)
        for ts, shared in by_shared:
            counts[2*(shared-2)] += 1
            if passes(req, ts):
                counts[2*(shared-2)+1] += 1
                assert solve(core, 0, ts), (core, ts)
    return counts


def crossing_cycles():
    """Every supergraph of t-P-u-Q-t on at most four constrained vertices."""
    seen = passing = 0
    for first, second in product((1, 2), repeat=2):
        n = first + second
        order = [n] + list(range(first)) + [n+1] + list(range(first, n)) + [n]
        cycle = {tuple(sorted((a, b))) for a, b in zip(order, order[1:])}
        optional = [e for e in combinations(range(n+2), 2)
                    if e not in cycle and e[0] < n]
        for mask in range(1 << len(optional)):
            seen += 1
            adj = graph(n+2, list(cycle) + [optional[j] for j in bits(mask)])
            core = tuple(x & ((1 << n)-1) for x in adj[:n])
            ts = adj[n:]
            if passes(tests(core, 0), ts):
                passing += 1
                assert solve(core, 0, ts), (core, ts)
    return seen, passing


def forced_leaves():
    """A triangle at t and two forced blocks at s ending at z1,z2."""
    seen = passing = 0
    for left, right in product((1, 2), repeat=2):
        n = 2 + left + right
        t, s, z1, z2, extra = range(n, n+5)
        roots = (2, 2+left)
        fixed = {(0, 1), (0, t), (1, t), (0, s)}
        for a, size, z in zip(roots, (left, right), (z1, z2)):
            fixed.add((a, s))
            fixed.add((a+size-1, z))
            if size == 2:
                fixed.add((a, a+1))
        # A fifth terminal can provide the external neighbor required by the cut.
        # All extra edges incident with a root. The triangle has only s
        # as an outside choice. Leave the unneeded edges at the far ends out.
        options = sorted({tuple(sorted((a, i))) for a in roots
                          for i in range(2, n+5) if i != a} - fixed)
        for mask in range(1 << len(options)):
            seen += 1
            adj = graph(n+5, list(fixed) + [options[i] for i in bits(mask)])
            core = tuple(x & ((1 << n)-1) for x in adj[:n])
            ts = adj[n:]
            if passes(tests(core, 0), ts):
                passing += 1
                assert solve(core, 0, ts), (core, ts)
    return seen, passing


def provisional():
    """Arbitrary directed choices, with 4 constrained vertices and 3 terminals."""
    n, m = 4, 3
    checked = accepted = repeated = 0
    for pairs in product(*(list(combinations([j for j in range(n+m) if j != i], 2))
                           for i in range(n))):
        counts = [sum(j in pair for pair in pairs) for j in range(n+m)]
        if max(counts[:n]) > 1 or max(counts[n:]) > 2:
            continue
        checked += 1
        edges = []
        for i, (x, y) in enumerate(pairs):
            if x >= n:
                edges.append((x, y))
            elif i < x < n <= y and i in pairs[x] and pairs[x][1] >= n:
                edges.append((y, pairs[x][1]))
        # Union the terminal groups one edge at a time. This also rejects loops.
        parts = list(range(n+m))
        for x, y in edges:
            a, b = parts[x], parts[y]
            if a == b:
                break
            parts = [a if v == b else v for v in parts]
        else:
            accepted += 1
            repeated += counts[n:] == [2]*m
            adj = graph(n+m, [(i, j) for i, p in enumerate(pairs) for j in p])
            core = tuple(x & ((1 << n)-1) for x in adj[:n])
            assert solve(core, 0, adj[n:]), pairs
    return checked, accepted, repeated


def choices(n,m):
    def visit(pairs,counts):
        i = len(pairs)
        if i == n:
            yield pairs
            return
        for x,y in combinations((j for j,c in enumerate(counts) if j != i and c),2):
            counts[x] -= 1
            counts[y] -= 1
            yield from visit(pairs+[(x,y)], counts)
            counts[x] += 1
            counts[y] += 1
    yield from visit([], [1]*n + [2]*m)

def movable():
    n,m = 5,3
    seen = with_cycles = passed = 0
    for pairs in choices(n,m):
        seen += 1
        # Each provisional path contributes an edge with a count of movable pairs.
        incoming = {x for pair in pairs for x in pair}
        edges = []
        for i,(x,y) in enumerate(pairs):
            if x >= n:
                edges.append((x,y,int(i in incoming)))
            elif i < x < n <= y and i in pairs[x] and pairs[x][1] >= n:
                edges.append((y,pairs[x][1],0))
        connected = [{i} for i in range(n+m)]
        for x,y,_ in edges:
            union = connected[x] | connected[y]
            for i in union:
                connected[i] = union
        cyclic = []
        for group in {frozenset(g) for g in connected[n:]}:
            flags = [f for x,y,f in edges if x in group]
            if len(flags) == len(group):
                cyclic.append(sum(flags))
        if not cyclic:
            continue
        with_cycles += 1
        if min(cyclic) < 2:
            continue
        passed += 1
        adj = graph(n+m, [(i, j) for i, p in enumerate(pairs) for j in p])
        core = tuple(x & ((1 << n)-1) for x in adj[:n])
        assert solve(core, 0, adj[n:]), pairs
    return seen, with_cycles, passed


def deficiency():
    """All graphs on four constrained vertices and four unordered terminal lists."""
    seen = valid = count = 0
    for edges in all_graphs(4):
        core = graph(4, edges)
        req = tests(core, 0)
        needed = []
        for x in range(1,16):
            gamma = 0
            for i in bits(x):
                gamma |= core[i]
            needed.append((x, 2*x.bit_count() - gamma.bit_count()))
        for ts in combinations_with_replacement(range(16), 4):
            seen += 1
            if passes(req, ts):
                valid += 1
                q = max(d - sum(bool(t & mask) for t in ts)
                        for mask, d in needed)
                if q == 1:
                    count += 1
                    assert solve(core, 0, ts), (core, ts)
    return seen, valid, count


if __name__ == '__main__':
    print("arbitrary cores, passing, deficiency one", deficiency())
    print("assignments, with cycles, two movable pairs per cycle", movable())
    print("provisional graphs, acyclic, all three repeated and acyclic", provisional())
    print("forced leaves, tested and passing", forced_leaves())
    print("crossing cycles, tested and passing", crossing_cycles())
    print("two to four shared terminals, tested and passing", shared_terminals())
    print("families, maximal configurations, rank comparisons", check_rank())
    print("odd center instances, satisfying the cut test", one_entrance())
    print("rounding instances, one slot vertex at the first center", rounding())
    print("graphs, satisfying the cut test", graphs())
