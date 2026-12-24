"""Finite checks of outside assignments and cycle openings for returns.tex."""
from collections import Counter
from itertools import combinations, combinations_with_replacement
from random import Random

from check_interacting import bits, cut, tables
from check_recombination import cut_requirements, internal_choices, realizable


def subsets(mask):
    while True:
        yield mask
        if not mask:
            break
        mask = (mask - 1) & mask


def verify_cycle(n, edges, contacts, cycle, seen, twice):
    """Independently compute each outside rank-two test by all sender cuts."""
    full = (1 << n) - 1
    outside = full ^ sum(cycle)
    available = ~sum(cycle)

    def capacity(t):
        return (seen[t] & available).bit_count() + (twice[t] & outside).bit_count()

    def cost(t):
        return min(capacity(u | t) - 2 * u.bit_count() for u in subsets(outside))

    if cost(0) < 0:
        return None

    nonloops = [v for v in cycle if cost(v) >= 1]
    successor = dict(zip(cycle, cycle[1:] + cycle[:1]))
    for u, v in combinations(nonloops, 2):
        if cost(u | v) < 2:
            continue
        if successor[u] == v or successor[v] == u:
            return 'consecutive'
        if successor[u] & seen[successor[v]]:
            return 'chord'
    raise AssertionError((n, edges, contacts, cycle))


def check_dense():
    # All multisets of four terminal lists on a fixed K_3,3.
    edges = [(1 << i, 1 << j) for i in range(3) for j in range(3, 6)]
    conditions = cut_requirements(6, edges)
    types = [m for m in range(64) if m & 7 and m & 56]
    stats = Counter()
    cycle = [1, 8, 2, 16, 4, 32]
    for masks in combinations_with_replacement(types, 4):
        stats['all'] += 1
        if any(sum(bool(t & u) for t in masks) < d for u, d in conditions):
            continue
        contacts = {v: sum(64 << i for i, m in enumerate(masks) if m & v)
                    for v in bits(63)}
        seen, twice = tables(6, edges, contacts)
        result = verify_cycle(6, edges, contacts, cycle, seen, twice)
        assert result
        stats[result] += 1
    return stats


def check_mixed():
    rng = Random(9368)
    stats = Counter()
    # Chords and all attachments to outside constrained vertices may vary.
    for k in (2, 3, 4):
        n = 2 * k + 4
        cycle = [1 << i for i in range(2 * k)]
        required = {tuple(sorted(e)) for e in zip(cycle, cycle[1:] + cycle[:1])}
        optional = [(1 << i, 1 << j) for i, j in combinations(range(n), 2)
                    if (j - i) % 2 and (1 << i, 1 << j) not in required]
        for _ in range(1200):
            edges = sorted(required | {e for e in optional if rng.randrange(2)})
            contacts = {v: (rng.randrange(256) & rng.randrange(256)) << n
                        for v in bits((1 << n) - 1)}
            if not cut(n, edges, contacts):
                continue
            seen, twice = tables(n, edges, contacts)
            result = verify_cycle(n, edges, contacts, cycle, seen, twice)
            stats[result or 'outside infeasible'] += 1
    return stats


def check_short():
    # x,a,b in one part and u,v,w in the other.  Five terminals.
    edges = [(1, 8), (1, 16), (1, 32), (2, 8), (2, 16), (4, 8), (4, 32)]
    lists = [31, 4, 6, 8, 17, 4]
    assert cut(6, edges, {1 << i: t << 6 for i, t in enumerate(lists)})
    solutions = [f for f, demand in internal_choices(6, edges, 5)
                 if realizable(demand, lists)]
    fixed = [f for f in solutions if f & 3 == 3]
    assert fixed and all(f & 27 == 27 for f in fixed)
    # One spanning path in the constrained graph with two available terminals.
    assert any(f == 2 + 4 + 8 + 16 + 64 for f in solutions)
    return len(fixed)



def check_length():
    """Enumerate only the necessary inequalities for the prescribed pair."""
    survivors = Counter()
    for k in range(7, 14):
        for s in range(k + 2):
            for q in range((2 * k + 2 - 2 * s) // 3 + 1):
                r = s + q
                if not r:
                    continue
                delta = int(q > 0)
                h = max(0, 3 * s + 2 * q - 2 * k - 5 + (r + 1) // 4 + delta)
                for p in range(28 - 2 * k - q - 4 * delta):
                    if (2 * k - s + p + 2) // 4 > 2 * q + 3 * s - 2 * k + 1 - h:
                        continue
                    if (2 * k - s + (p + 1) // 2 + 2) // 4 > 2 * (r - k - h) + p:
                        continue
                    survivors[k] += 1
    assert survivors == {7: 13}, survivors
    return survivors


if __name__ == '__main__':
    print('Length check', check_length())
    print('Short example, fixed internal edge sets', check_short())
    print('Dense', check_dense())
    print('Mixed', check_mixed())
