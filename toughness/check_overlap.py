"""Reproduce the separation in overlap.tex. Run with Python 3 from the repo root."""

from collections import Counter
from itertools import combinations

from check_contacts import bits, components, graph, neighbor, solve


def digits(s):
    return sum(1 << int(c) for c in s)


def separation():
    core = graph(10, [(i, int(j)) for i, row in enumerate(
        ('569', '6789', '679', '578', '68')) for j in row])
    lists = tuple(map(digits, ('0', '23', '45', '', '1', '01', '5', '', '4', '23')))
    terminals = tuple(sum(1 << i for i, m in enumerate(lists) if m >> j & 1)
                      for j in range(6))
    slots = []
    for u in range(1 << len(core)):
        count = sum(bool(m & u) for m in terminals)
        slots.append(2 * count)
        assert 9 * components(core, u) - 4 * (neighbor(core, u).bit_count() + count) <= 1
    assert solve(core, 0, terminals)
    arcs = tuple(map(digits, ('9', '', '', '57', '68', '', '0', '12', '34', '')))
    requests = ('0', '23', '454', '', '', '01', '5', '', '', '23')
    used = 0
    for i, (m, req) in enumerate(zip(arcs, requests)):
        assert not m & (~core[i] | used)
        used |= m
        assert all(lists[i] >> int(j) & 1 for j in req)
        assert len(req) == 2 - m.bit_count() + (i == 2)
    sinks = sum(1 << i for i, m in enumerate(arcs) if not m)
    assert not sinks & ~used
    assert [i for i, m in enumerate(arcs) if (m & sinks).bit_count() == 2] == [7]
    assert arcs[7] == digits('12')
    assert not any(arcs[j] == 1 << i and m == 1 << j
                   for i, m in enumerate(arcs) for j in bits(m))
    assert max(Counter(''.join(requests)).values()) <= 2

    hist = Counter()

    def visit(i, used, demands):
        if i == len(core):
            totals = [0]
            for d in demands:
                totals += [a + d for a in totals]
            hist[max(a - b for a, b in zip(totals, slots))] += 1
            return
        for r in range(3):
            if lists[i].bit_count() < 2 - r:
                continue
            for targets in combinations(bits(core[i] & ~used), r):
                visit(i + 1, used | sum(1 << j for j in targets),
                      demands + [(3, 1, 0)[r]])

    visit(0, 0, [])
    print('Cuts:', len(slots), 'assignments:', sum(hist.values()), 'shortfalls:', sorted(hist.items()))
    assert hist == {1: 97, 2: 149, 3: 168, 4: 54}




def matching(senders, neighbors, initial=None):
    """Map receivers to sender copies. Retain all initially occupied receivers."""
    owner = {} if initial is None else initial.copy()
    active = set(owner.values())
    assert len(active) == len(owner)

    def augment(copy, seen):
        for t in neighbors[copy // 2]:
            if t in seen:
                continue
            seen.add(t)
            if t not in owner or augment(owner[t], seen):
                owner[t] = copy
                return True
        return False

    for i in sorted(senders):
        for c in (2*i, 2*i + 1):
            if c not in active:
                augment(c, set())
    return owner


def normalized(core, terms, part):
    n = len(core)
    vertices = set(range(n))
    internal = [tuple(bits(m)) for m in core]
    adj = [row + tuple(n+j for j, t in enumerate(terms) if t >> i & 1)
           for i, row in enumerate(internal)]
    owner = matching(vertices, internal)
    p = vertices - owner.keys()
    while True:
        q = {t for i in p for t in internal[i]}
        reached = {t for t, c in owner.items() if c // 2 in q}
        assert len(reached) == 2 * len(q)
        if reached <= p:
            break
        p |= reached
    assert p.isdisjoint(q)
    f = vertices - p - q
    chosen = [set() for _ in core]
    secondary = [set() for _ in core]
    for side in (part, vertices - part):
        senders = (side & f) | p
        init = {t: c for t, c in owner.items() if t in f and c // 2 in side}
        result = matching(senders, adj, init)
        assert len(result) == 2 * len(senders)
        for t, c in result.items():
            v = c // 2
            (chosen if v in side else secondary)[v].add(t)

    marked, extra = {}, {}
    for v in sorted(p):
        if chosen[v] & vertices:
            continue
        options = secondary[v] - vertices
        if options:
            extra[v] = min(options)
        else:
            marked[v] = 2 * min(secondary[v])
    new = matching(q, [tuple(sorted(set(row) & p)) for row in internal], marked)
    assert len(new) == 2 * len(q)
    for t, c in new.items():
        chosen[c // 2].add(t)
    assert all(len(row) == 2 for row in chosen)
    counts = Counter(t for row in chosen for t in row)
    assert all(d <= 1 + (t >= n) for t, d in counts.items())
    # Construct the provisional multigraph before the final greedy step.
    edges = []
    for v, row in enumerate(chosen):
        inside = row & vertices
        if not inside and v not in extra:
            assert counts[v] == 1
            a, b = sorted(row)
            edges.append((a, b, 1))
        if len(inside) == 1:
            w = min(inside)
            if v < w and chosen[w] & vertices == {v}:
                assert {v, w} <= f
                edges.append((max(row), max(chosen[w]), 0))

    group = {t: t for t in range(n, n + len(terms))}
    degree, sinks, cyclic = Counter(), Counter(), set()
    pure = mixed = 0
    for a, b, sink in edges:
        i, j = group[a], group[b]
        assert i not in cyclic and j not in cyclic
        degree[a] += 1
        degree[b] += 1
        sinks[i] += sink
        if i == j:
            assert sinks[i] % 2 == 0
            cyclic.add(i)
            if sinks[i]:
                mixed += 1
            else:
                pure += 1
        else:
            sinks[i] += sinks[j]
            group = {t: i if g == j else g for t, g in group.items()}

    for v, third in extra.items():
        options = sorted(chosen[v]) + [third]
        a, b = next((a, b) for a, b in combinations(options, 2)
                    if group[a] != group[b])
        i, j = group[a], group[b]
        assert i not in cyclic and j not in cyclic
        group = {t: i if g == j else g for t, g in group.items()}
        degree[a] += 1
        degree[b] += 1
    assert max(degree.values(), default=0) <= 2
    return bool(extra), bool(marked), bool(pure), bool(mixed)


def small():
    from itertools import combinations_with_replacement
    from check_contacts import passes, tests

    total = accepted = 0
    counts = Counter()
    for a, b, k in [(1, 2, 5), (1, 3, 6), (2, 2, 4), (2, 3, 4)]:
        n = a+b
        part = set(range(a))
        possible = [(i, j) for i in range(a) for j in range(a, n)]
        for mask in range(1 << len(possible)):
            core = graph(n, [possible[i] for i in bits(mask)])
            req = tests(core, 0)
            for terms in combinations_with_replacement(range(1 << n), k):
                total += 1
                if not passes(req, terms):
                    continue
                accepted += 1
                assert solve(core, 0, terms)
                result = normalized(core, terms, part)
                counts.update(i for i, flag in enumerate(result) if flag)
    assert (total, accepted) == (3850336, 87755)
    assert [counts[i] for i in range(4)] == [80412, 0, 865, 525]
    # Exercise the secondary requests that have no terminal option.
    core = graph(10, [(i, int(j)) for i, row in enumerate(
        ('89', '346789', '345789')) for j in row])
    terms = (1023,) * 20
    assert passes(tests(core, 0), terms)
    assert normalized(core, terms, {0, 1, 2})[1]
    print('Small cases:', total, 'accepted:', accepted, 'extra, marked, pure, mixed:',
          [counts[i] for i in range(4)])


if __name__ == '__main__':
    separation()
    small()
