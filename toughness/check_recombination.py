"""Direct enumeration for recombination.tex. Run from the repository root."""
from collections import Counter
from itertools import combinations_with_replacement
from random import Random

from check_interacting import bits, tables


def cut_requirements(n, edges):
    """Necessary number of terminal neighbors, separately for each subset."""
    seen, _ = tables(n, edges, {})
    checks = []
    for u in range(1, 1 << n):
        rest = u
        count = 0
        while rest:
            part = rest & -rest
            while more := seen[part] & rest & ~part:
                part |= more
            rest ^= part
            count += 1
        demand = (9 * count + 2) // 4 - (seen[u] & ~u).bit_count()
        if demand > 0:
            checks.append((u, demand))
    return sorted(checks, key=lambda pair: (pair[0].bit_count(), -pair[1]))


def internal_choices(n, edges, terminals):
    """All subsets of internal edges with the residual end multiplicities."""
    choices = []
    for flags in range(1 << len(edges)):
        degree = [0] * n
        for i, (a, b) in enumerate(edges):
            if flags >> i & 1:
                degree[a.bit_length() - 1] += 1
                degree[b.bit_length() - 1] += 1
        if max(degree) > 2 or 2 * n - sum(degree) > terminals:
            continue
        demand = tuple(i for i, d in enumerate(degree) for _ in range(2 - d))
        choices.append((flags, demand))
    return choices


def realizable(demand, lists):
    """Injectively attach all outstanding ends, without a flow computation."""
    def assign(j, used):
        if j == len(demand):
            return True
        return any(assign(j + 1, used | t)
                   for t in bits(lists[demand[j]] & ~used))
    return assign(0, 0)


def cycles(n, edges):
    """Return the edge sets of simple cycles, deduplicated as masks."""
    ans = set()
    for x in bits((1 << n) - 1):
        todo = [(x, x, 0)]
        while todo:
            at, visited, path = todo.pop()
            for i, e in enumerate(edges):
                if at not in e or path >> i & 1:
                    continue
                nxt = e[0] ^ e[1] ^ at
                extended = path | (1 << i)
                if nxt == x:
                    ans.add(extended)
                elif not visited & nxt and nxt > x:
                    todo.append((nxt, visited | nxt, extended))
    return sorted(ans)


def check_fan():
    # Path b0,a1,b1,a2,b2 plus x joined to b0,b1,b2.
    # Use exactly four terminals, identifying lists up to terminal permutations.
    edges = [(1 << i, 1 << (i + 1)) for i in range(4)]
    edges += [(32, b) for b in (1, 4, 16)]
    checks = cut_requirements(6, edges)
    choices = internal_choices(6, edges, 4)
    loops = cycles(6, edges)
    assert len(loops) == 3
    ends = (1 << 4) | (1 << 6)
    big_cycle = ends | 15
    assert big_cycle in loops
    # Each of the two independent triples needs seven neighbors. Therefore
    # every one of the four terminals sees both parts.
    types = [m for m in range(64) if m & 21 and m & 42]
    stats = Counter()
    for receivers in combinations_with_replacement(types, 4):
        stats['terminal multisets'] += 1
        if any(sum(bool(t & u) for t in receivers) < d for u, d in checks):
            continue
        stats['admissible multisets'] += 1
        lists = [sum(1 << i for i, mask in enumerate(receivers) if mask & v)
                 for v in bits(63)]
        completions = [f for f, demand in choices if realizable(demand, lists)]
        assert any(all(c & f != c for c in loops) for f in completions)
        fixed = [f for f in completions if f & ends == ends]
        assert fixed
        assert any(f & big_cycle != big_cycle for f in fixed)
        stats['completions with outer pair'] += len(fixed)
        if any(f & big_cycle == big_cycle for f in fixed):
            stats['outer cycle possible and avoidable'] += 1
        for x in bits(63):
            incident = [i for i, e in enumerate(edges) if x in e and big_cycle >> i & 1]
            mask = sum(1 << i for i in incident)
            assert len(incident) == 2
            assert any(f & mask == mask and f & big_cycle != big_cycle for f in completions)
            stats['prescribed pairs on six-cycle'] += 1
    assert stats['admissible multisets'] > 0
    return stats


def check_runs():
    # T is the zero-set union. No two positions at distance two belong to it.
    tested = 0
    for n in range(5, 24, 2):
        def generate(prefix):
            if len(prefix) == n:
                yield prefix
                return
            yield from generate(prefix + '0')
            if len(prefix) < 2 or prefix[-2] == '0':
                yield from generate(prefix + '1')

        for pattern in generate(''):
            runs = pattern.split('1')
            q = sum(len(run) >= 2 for run in runs)
            s = (len(runs[0]) == 1) + (len(runs[-1]) == 1)
            assert not any(len(run) == 1 for run in runs[1:-1])
            assert 3 * q <= n - 2 * s + 1
            assert 2 * q < n - 2 * s
            tested += 1
    return tested


def check_path():
    # Try every subset for the twelve-vertex path in the rank argument.
    n = 12
    triples = [sum(1 << i for i in t) for t in ((1, 3, 5), (6, 8, 10))]
    choices = 0
    for u in range(1 << n):
        bonus = 4 * (u & (u >> 2)).bit_count() + u.bit_count()
        assert 8 * (n - u.bit_count()) + bonus >= 8 * 6
        for mask in triples + [sum(triples)]:
            assert 8 * (mask & ~u).bit_count() + bonus >= 8 * (mask.bit_count() // 3)
        if u.bit_count() == 6 and all(u & mask for mask in triples):
            assert u & (u >> 1)
            choices += 1
    return choices


def check_joint():
    # The fan and a square share seven terminals and have a bridge.
    # A valid completion with the prescribed pair may open either or both.
    edges = [(1 << i, 1 << (i + 1)) for i in range(4)]
    edges += [(32, b) for b in (1, 4, 16)]
    edges += [(64, 128), (128, 256), (256, 512), (512, 64), (4, 128)]
    n = 10
    checks = cut_requirements(n, edges)
    choices = internal_choices(n, edges, 7)
    loops = cycles(n, edges)
    assert len(loops) == 4
    ends = (1 << 4) | (1 << 6)
    acyclic = [d for f, d in choices
               if f & ends == ends and all(c & f != c for c in loops)]
    rng = Random(9368)
    total = 0
    for _ in range(2500):
        lists = [rng.randrange(128) for _ in range(n)]
        receivers = [sum(1 << j for j, mask in enumerate(lists) if mask & t)
                     for t in bits(127)]
        if any(sum(bool(t & u) for t in receivers) < d for u, d in checks):
            continue
        assert any(realizable(demand, lists) for demand in acyclic)
        total += 1
    assert total > 0
    return total


def check_switches():
    """Enumerate terminal coincidences and every legal sequence of switches."""
    totals = Counter()
    for k in range(1, 5):
        # Letters 0..2k-1 are the isolated terminals of the selected short
        # paths. Other assigned terminals can be paired by existing paths.
        slots = tuple(range(2 * k))

        def pairings(others):
            if not others:
                yield ()
                return
            a, *rest = others
            for p in pairings(rest):
                yield ((a, a + k),) + p
            for b in rest:
                for p in pairings([j for j in rest if j != b]):
                    yield ((a, b),) + p

        def search(paths, pairs, remaining):
            if not remaining:
                totals[k] += 1
                return
            for i in remaining:
                a = pairs[i]
                at = next(j for j, p in enumerate(paths) if a in p)
                possible = False
                for b in (2 * i, 2 * i + 1):
                    bt = next(j for j, p in enumerate(paths) if b in p)
                    if at == bt:
                        continue
                    possible = True
                    # Each path records just its two ends. A singleton has
                    # two free incidences at one vertex.
                    ends = []
                    for j, terminal in ((at, a), (bt, b)):
                        path = list(paths[j])
                        path.remove(terminal)
                        ends.append(path[0])
                    after = [p for j, p in enumerate(paths) if j not in (at, bt)]
                    search(after + [tuple(ends)], pairs, remaining - {i})
                assert possible

        def choices(pairs, unused):
            i = len(pairs)
            if i < k:
                for a in unused:
                    choices(pairs + [a], unused - {a})
                choices(pairs + [2 * k + i], unused)
                return
            for other in pairings([a for a in pairs if a >= 2 * k]):
                search([(j, j) for j in slots] + list(other), pairs, set(range(k)))

        choices([], set(slots))
    return dict(totals)


if __name__ == '__main__':
    print('Switch sequences:', check_switches(), flush=True)
    print('Run patterns:', check_runs(), flush=True)
    print('Admissible path selections:', check_path(), flush=True)
    print('Joint instances:', check_joint(), flush=True)
    for key, value in check_fan().items():
        print(f'{key}: {value:,}')
