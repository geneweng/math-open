"""Direct finite checks for interacting.tex. Uses only the standard library."""

from collections import Counter
from itertools import combinations, product
from random import Random


def bits(x):
    while x:
        yield x & -x
        x &= x - 1


def union(masks):
    result = 0
    for m in masks:
        result |= m
    return result


def edge_mask(edges):
    return union(a | b for a, b in edges)


def tables(n, edges, contacts):
    """Represent a vertex by a singleton bit. Contacts use bits above n."""
    total = (1 << n) - 1
    neighbors = {v: contacts.get(v, 0) for v in bits(total)}
    for a, b in edges:
        neighbors[a] |= b
        neighbors[b] |= a
    seen = [0] * (total + 1)
    twice = [0] * (total + 1)
    for u in range(1, total + 1):
        v = u & -u
        rest = u ^ v
        seen[u] = seen[rest] | neighbors[v]
        twice[u] = twice[rest] | (neighbors[v] & seen[rest])
    return seen, twice


def cut(n, edges, contacts):
    seen, _ = tables(n, edges, contacts)
    for u in range(1, 1 << n):
        rest, count = u, 0
        while rest:
            count += 1
            comp = rest & -rest
            while (extra := seen[comp] & rest & ~comp):
                comp |= extra
            rest ^= comp
        if 9 * count - 4 * (seen[u] & ~u).bit_count() > 1:
            return False
    return True


def surplus(n, edges, contacts, matching, side):
    """Verify the two-color inequality independently on every subset."""
    unmatched = ((1 << n) - 1) ^ edge_mask(matching)
    seen, twice = tables(n, edges - matching, contacts)
    d = []
    for u in range(1 << n):
        bonus = (twice[u] & unmatched).bit_count()
        value = (seen[u].bit_count() + bonus - u.bit_count()
                 - (u & unmatched).bit_count())
        q = seen[u] & u
        bound = bonus
        for s in [u & ~(q & ~side), u & ~(q & side)]:
            blocks = (s & unmatched).bit_count()
            for a, b in matching:
                blocks += bool(s & (a | b))
                if s & (a | b) in (a, b):
                    bound += bool(seen[s] & (a | b) & ~s)
            bound += (blocks + 2) // 4
        assert 2 * value >= bound, (n, edges, contacts, matching, u)
        d.append(value)
    return d


def independent_sets(n, d):
    """Mark supersets of every violation of the surplus inequalities."""
    bad = [False] * (1 << n)
    for u, capacity in enumerate(d):
        if capacity < u.bit_count():
            for seq in combinations(bits(u), capacity + 1):
                bad[sum(seq)] = True
    for u in range(1 << n):
        if bad[u]:
            for v in bits(((1 << n) - 1) ^ u):
                bad[u | v] = True
    return [s for s, fails in enumerate(bad) if not fails]


def completion(n, edges, contacts, fixed, forbidden):
    """Enumerate internal subgraphs, then match their free ends to terminals."""
    residual = {v: 2 for v in bits((1 << n) - 1)}
    for a, b in fixed:
        residual[a] -= 1
        residual[b] -= 1
    available = list(edges - fixed - forbidden)

    def attach(masks, used):
        if not masks:
            return True
        return any(attach(masks[1:], used | t) for t in bits(masks[0] & ~used))

    def search(i):
        if i == len(available):
            masks = [contacts.get(v, 0) for v, k in residual.items()
                     for _ in range(k)]
            masks.sort(key=int.bit_count)
            return attach(masks, 0)
        a, b = available[i]
        if residual[a] and residual[b]:
            residual[a] -= 1
            residual[b] -= 1
            success = search(i + 1)
            residual[a] += 1
            residual[b] += 1
            if success:
                return True
        return search(i + 1)

    return search(0)


def check_local(n, edges, contacts, stats):
    """Test both conclusions of the prescribed-neighbors lemma."""
    seen, _ = tables(n, edges, contacts)
    total = (1 << n) - 1
    for x in bits(total):
        choices = list(bits(seen[x] & total))
        special = set()
        for a in choices:
            if seen[a].bit_count() == 2:
                special.add(a)
            for b in bits(seen[a] & total & ~x):
                other = seen[a | b] & ~(a | b | x)
                if other.bit_count() == 1 and other & ~total & seen[a] & seen[b]:
                    special.add(a)
        assert len(special) <= 1
        for u, v in combinations(choices, 2):
            if special - {u, v}:
                continue
            fixed = {e for e in edges if x in e and (u in e or v in e)}
            assert len(fixed) == 2
            assert completion(n, edges, contacts, fixed, set())
            stats['neighbor pairs'] += 1
            # Enumerate possible paths with simple depth-first search.
            stack = [(u, u)]
            branches = set()
            while stack:
                y, path = stack.pop()
                if y == v:
                    for a, b in edges:
                        if x in (a, b):
                            continue
                        if ((a | b) & path).bit_count() == 1 and (a | b) & path & ~(u | v):
                            branches.add((a, b))
                    continue
                stack.extend((z, path | z) for z in bits(seen[y] & total & ~(path | x)))
            for e in branches:
                assert completion(n, edges, contacts, fixed | {e}, set())
                stats['additional branch edges'] += 1


def check_small(stats):
    # All subgraphs of K_22 with three labeled terminals, all matchings.
    n = 4
    possible = list(product([1, 2], [4, 8]))
    for k in range(5):
        for e in combinations(possible, k):
            edges = set(e)
            for lists in product(range(8), repeat=4):
                contacts = {1 << i: t << n for i, t in enumerate(lists)}
                if not cut(n, edges, contacts):
                    continue
                stats['small instances'] += 1
                check_local(n, edges, contacts, stats)
                for j in range(3):
                    for m in combinations(e, j):
                        if edge_mask(m).bit_count() != 2 * j:
                            continue
                        surplus(n, edges, contacts, set(m), 3)
                        stats['small matchings'] += 1


def check_pairs(stats):
    # Two squares plus cross edges, sometimes with one unmatched B vertex.
    rng = Random(9368)
    left = [1 << i for i in range(4)]
    right = [1 << i for i in range(4, 8)]
    matching = set(zip(left, right))
    cycles = [set(product(left[i:i + 2], right[i:i + 2])) for i in (0, 2)]
    cross = sorted(set(product(left, right)) - cycles[0] - cycles[1])
    for n in (8, 9):
        for trial in range(600):
            edges = cycles[0] | cycles[1] | {e for e in cross if rng.random() < .25}
            if n == 9:
                edges |= {(a, 256) for a in left if rng.random() < .55}
            contacts = {v: union(1 << (n + j) for j in range(8)
                                 if rng.random() < .35)
                        for v in bits((1 << n) - 1)}
            if trial == 0:
                # A pair requiring a matching change, with one common terminal.
                edges = cycles[0] | cycles[1]
                contacts = {v: (1 if v in (1, 4, 16, 64) else 254) << n
                            for v in bits((1 << n) - 1)}
            if not cut(n, edges, contacts):
                continue
            stats[f'{n}-vertex instances'] += 1
            check_local(n, edges, contacts, stats)
            d = surplus(n, edges, contacts, matching, 15)
            choices = independent_sets(n, d)
            masks = [edge_mask(c) for c in cycles]
            for sub in range(16):
                z = union(masks[i // 2] & (15 if i % 2 else ~15)
                          for i in range(4) if sub >> i & 1)
                assert max((z & s).bit_count() for s in choices) >= sub.bit_count()
            assert max((s & 255).bit_count() for s in choices) >= 5
            good = []
            for e, f in product(*cycles):
                deletion = {e, f}
                ends = edge_mask(deletion)
                if any(s & ends == ends for s in choices):
                    assert completion(n, edges, contacts, matching - deletion, deletion)
                    good.append(deletion)
                    stats['deletion certificates'] += 1
            assert good
            if not any(completion(n, edges, contacts, matching, {e, f})
                       for e, f in product(*(c - matching for c in cycles))):
                stats['pairs requiring a matching change'] += 1
            # Test every subset of the four unmatched cycle edges as prohibitions.
            alt = sorted((cycles[0] | cycles[1]) - matching)
            for flags in range(16):
                forbidden = {e for i, e in enumerate(alt) if flags >> i & 1}
                seen, twice = tables(n, edges - matching - forbidden, contacts)
                hall = all(seen[u].bit_count() + (twice[u] >> 8 & (n - 8))
                           >= u.bit_count() + (u >> 8) for u in range(1 << n))
                assert hall == completion(n, edges, contacts, matching, forbidden)
                stats['flow comparisons'] += 1


if __name__ == '__main__':
    totals = Counter()
    check_small(totals)
    check_pairs(totals)
    for key, count in totals.items():
        print(f'{key}: {count:,}')
