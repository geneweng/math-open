"""Finite checks for joining.tex. Run with Python 3 from the repository root.

Use only the standard library.  The graph search uses all labelled graphs
on at most six vertices. The exchange search uses arbitrary retained ends,
even if a particular clique would allow only one of the two choices.
"""
from itertools import combinations, combinations_with_replacement, product


def components(adj, mask):
    count = 0
    while mask:
        count += 1
        todo = mask & -mask
        while todo:
            bit = todo & -todo
            mask ^= bit
            todo ^= bit
            todo |= adj[bit.bit_length() - 1] & mask
    return count


def spanning_pairs(adj):
    """Bit i in dp[mask] records a possible last vertex for this start."""
    size = 1 << len(adj)
    pairs = set()
    for start in range(len(adj)):
        dp = [0] * size
        dp[1 << start] = 1 << start
        for mask in range(1, size):
            ends = dp[mask]
            while ends:
                v = ends & -ends
                ends ^= v
                choices = adj[v.bit_length() - 1] & ~mask
                while choices:
                    w = choices & -choices
                    choices ^= w
                    dp[mask | w] |= w
        for end in range(start + 1, len(adj)):
            if dp[-1] >> end & 1:
                pairs.add((start, end))
    return pairs


def partitions(indices):
    """All ways to group incidences into singletons and pairs."""
    if not indices:
        yield ()
        return
    a, *rest = indices
    for others in partitions(rest):
        yield ((a,),) + others
    for i, b in enumerate(rest):
        for others in partitions(rest[:i] + rest[i+1:]):
            yield ((a, b),) + others


def check_groups():
    # In an unsuccessful selection every cross-group pair of different
    # vertices must be separating. These forced pairs must have no triangle,
    # and an endpoint of one may have multiplicity at most two.
    total = 0
    for labels in combinations_with_replacement(range(5), 5):
        if any(labels.count(v) > 3 for v in labels):
            continue
        for partition in partitions(list(range(5))):
            total += 1
            forced = {tuple(sorted((labels[i], labels[j])))
                      for a, b in combinations(partition, 2)
                      for i, j in product(a, b) if labels[i] != labels[j]}
            if any(labels.count(v) > 2 for edge in forced for v in edge):
                continue
            if not any(set(combinations(triple, 2)) <= forced
                       for triple in combinations(range(5), 3)):
                raise AssertionError((labels, partition))
    print(total, "grouped five-incidence selections")


def check_pairs():
    checked = separating = 0
    for n in range(3, 7):
        pairs = list(combinations(range(n), 2))
        triples = list(combinations(range(n), 3))
        full = (1 << n) - 1
        for edges in range(1 << len(pairs)):
            adj = [0] * n
            for bit, (u, v) in enumerate(pairs):
                if edges >> bit & 1:
                    adj[u] |= 1 << v
                    adj[v] |= 1 << u
            if min(map(int.bit_count, adj)) < 2:
                continue
            if any(not ((adj[a] >> b | adj[b] >> c | adj[a] >> c) & 1)
                   for a, b, c in triples):
                continue
            if any(components(adj, full ^ (1 << v)) != 1 for v in range(n)):
                continue
            cuts = {(a, b) for a, b in pairs
                    if components(adj, full ^ (1 << a) ^ (1 << b)) > 1}
            if set(pairs) - spanning_pairs(adj) != cuts:
                raise AssertionError(adj)
            if any(set(combinations(t, 2)) <= cuts for t in triples):
                raise AssertionError(adj)
            checked += 1
            separating += bool(cuts)
    print(checked, "two-connected graphs,", separating, "with separating pairs")


def linear(edges):
    adj = {}
    for a, b in edges:
        if a == b or b in adj.get(a, ()):
            return False
        adj.setdefault(a, set()).add(b)
        adj.setdefault(b, set()).add(a)
        if len(adj[a]) > 2 or len(adj[b]) > 2:
            return False
    todo = [a for a in adj if len(adj[a]) <= 1]
    while todo:
        a = todo.pop()
        for b in adj.pop(a, ()):
            adj[b].remove(a)
            if len(adj[b]) == 1:
                todo.append(b)
    return not adj


def check_moves():
    # Four original edges with all endpoints distinct. A changed edge has
    # one original incidence and one permanent incidence at another vertex.
    # Fresh vertices (8 and 9) can receive permanent incidences as well.
    initial = [(2*i, 2*i+1) for i in range(4)]
    options = [[edge] + [(v, w) for v in edge for w in range(10) if w not in edge]
               for edge in initial]
    states = tests = interior = 0
    for edges in product(*options):
        if not linear(edges):
            continue
        states += 1
        unused = [i for i, e in enumerate(edges) if e == initial[i]]
        for z in range(10):
            if sum(z in e for e in edges) >= 2:
                continue
            acted = any(i not in unused and z == edges[i][1] for i in range(4))
            bad = []
            for i in unused:
                if z in edges[i]:
                    continue
                for v in edges[i]:
                    tests += 1
                    new = edges[:i] + ((z, v),) + edges[i+1:]
                    if not linear(new):
                        bad.append(i)
                        interior += sum(v in e for e in edges) == 2
                        break
            if len(bad) > 1 or (bad and (acted or any(z in edges[i] for i in unused))):
                raise AssertionError((edges, z, bad))
    if not interior:
        raise AssertionError("missing internal exchange case")
    print(states, "forests,", tests, "moves,", interior, "unsafe internal exchanges")


def check_split():
    # F=012, J=345, x=6, y=7 and terminals 8,9,10.
    adj = [0] * 11
    for a, b in combinations(range(11), 2):
        if (a // 3 == b // 3 and b < 6) or a < 6 <= b:
            adj[a] |= 1 << b
            adj[b] |= 1 << a
    choices = []
    for mask in range(1 << 8):
        neighbors = 0
        for v in range(8):
            if mask >> v & 1:
                neighbors |= adj[v]
        k, m = components(adj, mask), (neighbors & ~mask).bit_count()
        if 9*k - 4*m > 1:
            raise AssertionError(mask)
        choices.append((k, -m, mask.bit_count()))
    if [i for i, score in enumerate(choices) if score == max(choices)] != [63]:
        raise AssertionError("cut")
    path = [8, 0, 6, 3, 4, 5, 7, 1, 2, 9]
    if set(path[1:-1]) != set(range(8)) or len(path) != 10 or any(
            not (adj[a] >> b & 1) for a, b in zip(path, path[1:])):
        raise AssertionError(path)
    print("split example verified on all", len(choices), "subsets")


def check_circle():
    # The cyclic order and lengths of the paths matter only through the
    # positions of singletons. A missing join is between the first two
    # paths. Enumerate every way to block at least one side of each switch.
    total = 0
    for k in range(2, 10):
        for singles in product((False, True), repeat=k):
            if all(singles):
                continue
            starts = list(range(k))
            ends = [v if singles[v] else k + v for v in starts]
            x, y = ends[0], starts[1]
            for choices in product((0, 1), repeat=k - 1):
                missing = {frozenset((x, y))}
                for j, side in enumerate(choices, 1):
                    pair = (x, ends[j]) if not side else (y, starts[(j+1) % k])
                    missing.add(frozenset(pair))
                degree_sum = sum((x in e) + (y in e) for e in missing)
                if degree_sum < k+1-sum(singles[:2]):
                    raise AssertionError((singles, choices, missing))
                total += 1
    print(total, "blocked cyclic reversal configurations")


def check_arm_contacts():
    # With no alternatives, the only information needed is where the
    # four terminal sets meet the clique. For entrance sets A and B and
    # exit sets C and D, find two distinct contacts on each side with
    # overlap at most one, as required to cover the entire clique.
    total = 0
    for n in range(3, 6):
        subsets = [set(i for i in range(n) if mask >> i & 1)
                   for mask in range(1, 1 << n)]
        def pairs(a, b):
            return {frozenset((i, j)) for i in a for j in b if i != j}
        exits = [pairs(c, d) for c, d in product(subsets, repeat=2)
                 if len(c | d) >= 2]
        for a, b in product(subsets, repeat=2):
            if len(b) < 2 or len(a | b) < 3:
                continue
            left = pairs(a, b)
            for right in exits:
                if not left or not right or len(left | right) < 2:
                    raise AssertionError((n, a, b, right))
                total += 1
    print(total, "single-arm contact configurations")


def check_visits():
    # Use the unrestricted clique to concatenate any feasible forest into a
    # single spanning path without changing the number of segments in Y.
    # Optimize over spanning paths with both ends unrestricted by subset DP.
    from itertools import permutations

    def minimum(adj, n, d):
        full = (1 << len(adj)) - 1
        dp = {(1 << v, v): 0 for v in range(d, len(adj))}
        for _ in range(1, len(adj)):
            next_dp = {}
            for (mask, u), cost in dp.items():
                left = adj[u] & ~mask
                while left:
                    bit = left & -left
                    left ^= bit
                    v = bit.bit_length()-1
                    key = (mask | bit, v)
                    value = cost + (v < n <= u)
                    if value < next_dp.get(key, 100):
                        next_dp[key] = value
            dp = next_dp
        return min(dp.get((full, t), 100) for t in range(d, len(adj)))

    def cut_ok(adj, d):
        for mask in range(1, 1 << d):
            neighbors = 0
            for v in range(d):
                if mask >> v & 1:
                    neighbors |= adj[v]
            if 9 * components(adj, mask) > 4*(neighbors & ~mask).bit_count()+1:
                return False
        return True

    count = [0, 0]
    for sizes, b, ell in [((2,), 1, 2), ((3,), 2, 2), ((2, 1), 2, 2),
                          ((2, 2), 2, 2), ((2, 1), 3, 2), ((1, 1), 1, 4),
                          ((2, 1), 1, 4), ((3, 1), 3, 2), ((4,), 3, 2)]:
        ids = [i for i, size in enumerate(sizes) for _ in range(size)]
        n = len(ids)
        d = n + b
        for edges in range(1 << (b*(b-1)//2)):
            base = [0] * (d+ell)
            def link(i, j):
                base[i] |= 1 << j
                base[j] |= 1 << i
            for i in range(n):
                for j in range(i+1, d):
                    if j >= n or ids[i] == ids[j]:
                        link(i, j)
            for k, (i, j) in enumerate(combinations(range(n, d), 2)):
                if edges >> k & 1:
                    link(i, j)
            for i, j in combinations(range(d, d+ell), 2):
                link(i, j)
            p = min(1 + sum(not (base[i] >> j & 1)
                            for i, j in zip(order, order[1:]))
                    for order in permutations(range(n, d)))
            if p >= n:
                continue
            for contacts in combinations_with_replacement(range(1 << n), ell):
                adj = base.copy()
                hit = set()
                for j, mask in enumerate(contacts, d):
                    for i in range(n):
                        if mask >> i & 1:
                            hit.add(ids[i])
                            adj[i] |= 1 << j
                            adj[j] |= 1 << i
                if not cut_ok(adj, d):
                    continue
                e = int(len(hit) == 1)
                expected = max(len(sizes)+e, p+1)
                if minimum(adj, n, d) != expected:
                    raise AssertionError((sizes, b, ell, edges, contacts))
                count[e] += 1
    print(sum(count), "exact visit counts checked, by e:", count)


def check_gaps():
    # The worst case identifies the two contacts on each path. Solve the
    # resulting ordering problem as a bipartite Hamilton path with fixed ends.
    total = 0
    for r in range(2, 7):
        for equal in (False, True):
            edges = list(product(range(r+1), range(0 if equal else 1, r+1)))
            def possible(missing):
                # P_0 ... P_r in the unequal case, Q_0 ... P_r otherwise.
                def extend(at_p, last, ps, qs):
                    if not ps and not qs:
                        return not at_p and (r, last) not in missing
                    if at_p:
                        return any((last, q) not in missing and
                                   extend(False, q, ps, qs-{q}) for q in qs)
                    return any((p, last) not in missing and
                               extend(True, p, ps-{p}, qs) for p in ps)
                return extend(not equal, 0, set(range(0 if equal else 1, r)),
                              set(range(1, r+1)))
            for d in range(r-1):
                for missing in combinations(edges, d):
                    if not possible(set(missing)):
                        raise AssertionError((r, equal, missing))
                    total += 1
            if not equal and possible({(i, 1) for i in range(1, r)}):
                raise AssertionError(("sharpness", r))
    print(total, "alternating chains and 5 sharpness examples")


if __name__ == "__main__":
    check_groups()
    check_pairs()
    check_moves()
    check_split()
    check_circle()
    check_arm_contacts()
    check_visits()
    check_gaps()
