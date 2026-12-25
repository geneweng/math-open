"""Finite checks for persistence.tex. Run with python3 toughness/check_persistence.py."""
from collections import Counter
from itertools import combinations, combinations_with_replacement, product
from random import Random

from check_interacting import bits, cut, edge_mask, tables, union
from check_recombination import cycles, internal_choices, realizable


def subsets(mask):
    part = mask
    while part:
        yield part
        part = (part - 1) & mask
    yield 0


def revised_cut_test():
    """Check the example. A private triple implies monotonicity at each added vertex."""
    # Vertex order a,d,c,f,b,e followed by 0,...,17 of C.
    edges = [(1, 2), (2, 4), (4, 8), (8, 1), (2, 16), (16, 32)]
    lists = [13, 0, 1, 0, 0, 2]
    core = [1 << (6 + i) for i in range(18)]
    circuit = list(zip(core, core[1:] + core[:1]))
    extra = [(core[i], w) for i in (0, 2, 4, 6) for w in (1, 4, 16)]
    extra += [(core[i], w) for i in (9, 11, 13, 15) for w in (2, 8, 32)]
    assert all(any(sum(v in e for e in circuit + extra) == 2 for v in pair)
               for pair in circuit)
    colors = 1 | 4 | 16 | sum(core[1::2])
    assert all(((a | b) & colors).bit_count() == 1 for a, b in edges + extra + circuit)
    opened = (core[0], 16)
    assert opened in extra
    choices = [(1, 8), (1, 4 << 24), (4, 8), (4, 1 << 24), (2, 1),
               (2, 4), (8, 1), (8, 4), (32, 16), (32, 2 << 24), (16, 32), (16, 2)]
    adj = {1 << i: t << 24 for i, t in enumerate(lists)}
    adj.update({v: 7 << (28 + 3 * i) for i, v in enumerate(core)})
    for a, b in edges + extra + circuit:
        adj[a] |= b
        adj[b] |= a
    assert all(adj[v] & z for v, z in choices) and len(set(choices)) == 12
    assert set(Counter(v for v, _ in choices).values()) == {2}
    assert all(d <= (2 if z < 64 else 1)
               for z, d in Counter(z for _, z in choices + [opened]).items())

    def score(u):
        boundary = union(adj[v] for v in bits(u)) & ~u
        rest, count = u, 0
        while rest:
            part = rest & -rest
            while more := union(adj[v] for v in bits(part)) & rest & ~part:
                part |= more
            rest ^= part
            count += 1
        return 9 * count - 4 * boundary.bit_count()

    assert max(map(score, range(64))) <= 1
    # Check all 64 possible base sets and all first additions. Each further
    # addition with an earlier neighbor gains >=2 neighbors net and no component.
    assert all(score(u | v) <= score(u) for u in range(64) for v in core)
    full = [f for f, d in internal_choices(6, edges, 4) if realizable(d, lists)]
    reduced = [f for f, d in internal_choices(6, edges, 5)
               if 4 in d and realizable(remove(d, (4,)), lists)]
    assert full and all(f & 15 != 15 for f in full)
    assert reduced and all(f & 15 == 15 for f in reduced)
    return edges, lists


def remove(demand, used):
    result = list(demand)
    for v in used:
        result.remove(v)
    return tuple(result)


def check_instance(edges, lists, stats):
    """Compare flow formula with explicit completions, including prescribed cycles."""
    n = len(lists)
    all_v = (1 << n) - 1
    t = union(lists).bit_length()
    contacts = {1 << i: mask << n for i, mask in enumerate(lists)}
    seen, twice = tables(n, edges, contacts)
    loops = {c: edge_mask([e for i, e in enumerate(edges) if c >> i & 1])
             for c in cycles(n, edges)}
    if not loops:
        return
    choices = internal_choices(n, edges, t + 2)
    initial = [f for f, d in choices if realizable(d, lists)]
    if not initial or any(f & c == c for f in initial for c in loops):
        return
    stats['outside graphs'] += 1
    residuals = {all_v} | {all_v ^ v for v in loops.values()}
    surplus = {r: {u: (seen[u] & (r | ~all_v)).bit_count() +
                      (twice[u] & r).bit_count() - 2 * u.bit_count()
                   for u in subsets(r)} for r in residuals}
    danger = {}
    for c, v in loops.items():
        r = all_v ^ v
        d = surplus[r]
        deficit = -min(d.values())
        assert deficit > 0
        minimizers = [u for u in d if d[u] == -deficit]
        small = r ^ union(r ^ u for u in minimizers)
        large = union(minimizers)
        assert d[small] == d[large] == -deficit
        eligible = small & ~twice[large]
        danger[c] = (deficit, eligible, large)
    # Force the two ends to receivers in W, or distinct terminals. Two
    # additional terminal labels model private neighbors of the opened path.
    for j in range(3):
        for target, used in product(combinations_with_replacement(range(n), j),
                                    combinations(range(t + 2), 2 - j)):
            blocked = sum(1 << i for i in used)
            allowed = [z & ~blocked for z in lists]
            support = union(1 << i for i in target)
            double = support if j == 2 and support.bit_count() == 1 else 0
            def passes(r):
                if support & ~r:
                    return False
                for u, value in surplus[r].items():
                    net = value + (u & support).bit_count() + (u & double).bit_count()
                    net -= (seen[u] & (blocked << n)).bit_count()
                    net -= (twice[u] & support).bit_count() + (seen[u] & double).bit_count()
                    if net < 0:
                        return False
                return True

            solutions = [f for f, d in choices
                         if all(d.count(i) >= target.count(i) for i in target)
                         and realizable(remove(d, target), allowed)]
            assert passes(all_v) == bool(solutions)
            stats['attachment profiles'] += 1
            for c, v in loops.items():
                stats['cycle tests'] += 1
                possible = any(f & c == c for f in solutions)
                assert passes(all_v ^ v) == possible, (target, used, c, v, solutions)
                if not possible:
                    continue
                deficit, eligible, large = danger[c]
                assert deficit <= j
                if deficit == j:
                    assert not support & ~eligible
                    assert not (blocked << n) & seen[large]
                if deficit == 1:
                    # For *each* minimizer some target gives positive relief.
                    for u, val in surplus[all_v ^ v].items():
                        if val == -1:
                            assert support & u & ~twice[u]
                stats[f'possible cycles, deficiency {deficit}'] += 1
                if all(f & c == c for f in solutions):
                    stats['forced cycles'] += 1


def check_bounds():
    """Check all integer survivors in the two small-loss cases of the proof."""
    for w, start in [(1, 4), (5, 10), (6, 14)]:
        for n in range(start, 3 * w + 1, 2):
            for s in range(n // 2 + 1):
                for q in range((n - 2 * s) // 3 + 1):
                    eps = int(q > 0)
                    for p in range(3 * w + 1 - n - q - 4 * eps):
                        h = max(0, 3 * s + 2 * q - n + (s + q - w + 3) // 4 + eps)
                        if n - s + p - 2 * w > 4 * (2 * q + 3 * s - n - h):
                            continue
                        assert n - s + (p + 1) // 2 - 2 * w > 4 * (2 * (s + q) - n + p - 2 * h)


def check_routes():
    """Join the paths in the proof through a core, checking even shared extras."""
    count = 0

    def validate(left, right, first, second, limit):
        nonlocal count
        # Uppercase a second copy, but use common auxiliary labels z and w.
        second = second.translate(str.maketrans('adcfbeuv', 'ADCFBEUV'))
        allowed = set()
        for edge in ['ad', 'dc', 'cf', 'fa', 'db', 'be', 'au', 'cu', 'ev']:
            allowed.update([frozenset(edge), frozenset(edge.upper())])
        allowed.update(frozenset(a + z) for a in 'aA' for z in 'zw')
        used = set()
        for path in (first + ' ' + second).split():
            for x, y in zip(path, path[1:]):
                pair = frozenset((x, y))
                assert pair in allowed and pair not in used, (first, second, pair)
                used.add(pair)
        # Represent the core segment by a path between the two chosen targets.
        for a, b in [(left, 'p'), ('p', 'q'), ('q', right)]:
            used.add(frozenset((a, b)))
        degrees = Counter()
        groups = {v: v for v in 'adcfbeuvADCFBEUVzwpq'}
        for a, b in used:
            degrees.update((a, b))
            x, y = groups[a], groups[b]
            assert x != y, (left, right, first, second)
            groups = {k: x if v == y else v for k, v in groups.items()}
        assert all(degrees[v] == 2 for v in 'adcfbeADCFBEpq')
        assert all(degrees[v] <= limit for v in 'uvUVzw')
        count += 1

    base = 'vebdafcu'
    single = {'e': 'ebdafcu', 'f': 'fcuadbev', 'a': 'afcdbev', 'c': 'cfadbev'}
    for left, first in single.items():
        for right, second in [('E', single['e']), ('F', single['f']),
                              ('D', 'dbev ucfaz'), ('U', base), ('V', base), ('z', base)]:
            validate(left, right, first, second, 2)
    strict = {'e': single['e'], 'f': 'fcu zadbev'}
    for left, first in strict.items():
        for right, second in [('E', strict['e']), ('F', 'fcu wadbev'),
                              ('D', 'dbev ucfaw'), ('U', 'vebdcfaw'), ('w', base)]:
            validate(left, right, first, second, 1)
        special = 'ebdcfaz' if left == 'e' else 'fcdbev zaw'
        validate(left, 'u', special, base, 1)
    return count


def check_rotations():
    """All bipartite chord sets on fixed cyclic orders of length 4, 6 and 8."""
    count = 0
    for n in (4, 6, 8):
        ring = [(i, (i + 1) % n) for i in range(n)]
        chords = [(a, b) for a in range(0, n, 2) for b in range(1, n, 2)
                  if (a, b) not in ring and (b, a) not in ring]
        for mask in range(1 << len(chords)):
            adj = [set() for _ in range(n)]
            for a, b in ring + [e for i, e in enumerate(chords) if mask >> i & 1]:
                adj[a].add(b)
                adj[b].add(a)
            reach = {}
            for x in range(0, n, 2):
                todo = [tuple((x + d * j) % n for j in range(n)) for d in (-1, 1)]
                visited = set(todo)
                while todo:
                    path = todo.pop()
                    for i, v in enumerate(path[:-2]):
                        if v in adj[path[-1]]:
                            turned = path[:i + 1] + path[i + 1:][::-1]
                            if turned not in visited:
                                visited.add(turned)
                                todo.append(turned)
                reach[x] = {path[-1] for path in visited}
            for mask_x in range(1, 1 << (n // 2)):
                starts = {x for x in reach if mask_x >> (x // 2) & 1}
                ends = set().union(*(reach[x] for x in starts))
                neighbors = set().union(*(adj[s] for s in ends))
                assert starts <= neighbors and len(ends) >= max(2, len(starts))
                assert len(neighbors) <= 2 * len(ends) - len(starts)
                count += 1
    return count


def check_common_pool():
    """Two 6-cycles with eight common terminals. Test all cuts and losses."""
    edges = [(1 << (base + i), 1 << (base + (i + 1) % 6))
             for base in (0, 6) for i in range(6)]
    assert cut(12, edges, {1 << i: 255 << 12 for i in range(12)})
    count = 0
    for remaining in (1, 2, 3):
        j = 2 - remaining.bit_count()
        for blocked in range(256):
            if blocked.bit_count() <= 2 * j:
                assert 255 & ~blocked
                n = 3 * remaining.bit_count()
                assert n + (n + 2) // 4 > 2 * j + 1
                count += 1
    return count


def check_repairs():
    """Find path-producing pairs of rotations on squares with four terminal labels."""
    from check_recombination import cut_requirements

    def find_pair(adj):
        # Internal edges of K2,2 form a square. The first state omits one
        # edge. A state stores both the moving end and the fixed end.
        seen = set()
        todo = []
        for i in range(4):
            for j in (i ^ 1, i ^ 3):
                circle = frozenset((a, b) for a in (0, 2) for b in (1, 3)
                                   if {a, b} != {i, j})
                todo.append((i, j, circle))
        while todo:
            x, fixed, edges = state = todo.pop()
            if state in seen:
                continue
            seen.add(state)
            if x is None:
                return True
            used = [set() for _ in range(8)]
            for a, b in edges:
                used[a].add(b)
                used[b].add(a)
            for v in adj[x] - used[x] - {fixed}:
                added = (x, v) if x % 2 == 0 or v >= 4 else (v, x)
                if v >= 4 and not used[v]:
                    todo.append((fixed, None, edges | {added}))
                    continue
                for released in used[v]:
                    e = (v, released) if (v, released) in edges else (released, v)
                    reduced = edges - {e}
                    # In the remaining forest, the proposed edge must connect
                    # different components. This also handles a terminal pivot.
                    group = {x}
                    for _ in range(8):
                        for a, b in reduced:
                            if a in group or b in group:
                                group.update([a, b])
                    if v in group:
                        continue
                    new_edges = reduced | {added}
                    if released >= 4:
                        todo.append((fixed, None, new_edges))
                    else:
                        todo.append((released, fixed, new_edges))
        return False

    edges = [(1, 2), (2, 4), (4, 8), (8, 1)]
    checks = cut_requirements(4, edges)
    stats = Counter()
    for lists in combinations_with_replacement(range(1, 16), 4):
        if any(sum(bool(z & u) for z in lists) < d for u, d in checks):
            continue
        shared = [i for i, z in enumerate(lists) if z & 5 and z & 10]
        t = len(shared)
        for owner in product((5, 10), repeat=t):
            colors = dict(zip(shared, owner))
            side_lists = tuple(z & colors.get(i, 15) for i, z in enumerate(lists))
            adj = [{v ^ 1, v ^ 3} | {4 + i for i, z in enumerate(side_lists) if z >> v & 1}
                   for v in range(4)]
            success = find_pair(adj)
            stats[(t, success)] += 1
            assert success or t >= 3
            assert success == all(any(z & side for z in side_lists) for side in (5, 10))
    return sorted(stats.items())


def preserved_bounds():
    """Keep both ceilings in the two counts with all but one cycle edge preserved."""
    def possible(p, a, b):
        for r in range(p + 1):
            if r and 4 * (a - r) < max(2, r) - 1:
                continue
            if 4 * (b - p + 2 * r) >= p - r - 1:
                return True
        return False

    bounds = []
    for t in range(13):
        # Independently include all sizes allowed by the first residual estimate.
        best = 0
        for a in range(t + 1):
            b = t - a
            for p in range(2, 2 * t + 2):
                if possible(p, a, b) and possible(p, b, a):
                    assert 25 * p <= 28 * t + 14
                    best = max(best, 2 * p)
        bounds.append(best)
    assert bounds == [0, 0, 0, 4, 6, 8, 12, 14, 16, 18, 22, 24, 28]
    return bounds


def residual_limits():
    """Optimize the two necessary inequalities over nonnegative integers."""
    upper = []
    for t in range(17):
        best = 0
        for a in range(t + 1):
            b = t - a
            for x, y in product(range(a + 1), range(b + 1)):
                cap_b = 4 * a + 1 - 4 * max(x, 1)
                cap_a = 4 * b + 1 - 4 * max(y, 1)
                if (x and cap_b < max(2, x)) or (y and cap_a < max(2, y)):
                    continue
                p = min(max(0, cap_b) + y, max(0, cap_a) + x)
                if p >= max(2, x, y):
                    best = max(best, 2 * p)
        assert best == (0 if t < 3 else 8 * (t // 2) - 4)
        upper.append(best)
    return upper


if __name__ == '__main__':
    print('Two-repair search by shared terminals and success:', check_repairs())
    print('Bounds for t from 0 through 16:', residual_limits())
    print('Stronger bounds through 12:', preserved_bounds())
    check_bounds()
    print('Path constructions checked:', check_routes())
    print('Rotation cases:', check_rotations())
    print('Common pool cases:', check_common_pool())
    stats = Counter()
    check_instance(*revised_cut_test(), stats)
    rng = Random(9368)
    for n in (6, 7, 8):
        for _ in range(250):
            edges = [(1, 2), (2, 4), (4, 8), (8, 1)]
            edges += [(1 << a, 1 << b) for a in range(0, n, 2) for b in range(1, n, 2)
                      if max(a, b) >= 4 and rng.randrange(5) < 2]
            if len(edges) > 11:
                continue
            lists = [rng.getrandbits(4) & rng.getrandbits(4) for _ in range(n)]
            check_instance(edges, lists, stats)
    assert stats['forced cycles'] > 0
    for label, amount in stats.items():
        print(f'{label}: {amount:,}')
