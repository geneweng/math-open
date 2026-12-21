"""Finite checks for the group reuse construction in capacity.tex."""
from itertools import combinations, combinations_with_replacement, product

from check_request_pieces import V, T, is_path


def check_paths():
    for paths in (("21345670",), ("210", "67534"), ("2176534", "0"),
                  ("2135670", "4")):
        for sign in (1, -1):
            row = [tuple(sign * int(x) % 8 for x in p) for p in paths]
            assert all(is_path(p) and p[-1] in T for p in row)
            assert sorted(x for p in row for x in p) == sorted(V)
            assert row[0][0] == (2 * sign) % 8
            if paths[0] == "210":
                assert row[1][0] == (6 * sign) % 8


def partitions(items):
    """All partitions into singles and pairs, represented by the pairs."""
    if not items:
        yield ()
        return
    a, *rest = items
    yield from partitions(rest)
    for i, b in enumerate(rest):
        for other in partitions(rest[:i] + rest[i+1:]):
            yield ((a, b),) + other


def check(m):
    # On W, bits 2i and 2i+1 are the attachments of copy i. All later
    # bits are terminals. The four odd neighbors in each copy are disjoint
    # across copies. Count the boundary on W directly in the full graph.
    n = 4*m
    full = (1 << n) - 1
    pairs = [3 << (2*i) for i in range(m)]
    clique = full ^ ((1 << (2*m)) - 1)
    neighbors = [0] * n
    for i in range(m):
        a, b = 2*i, 2*i+1
        x, y = a + 2*m, b + 2*m
        shift = n + 4*i
        neighbors[a], neighbors[b] = 3 << shift, 12 << shift
        neighbors[x] = (9 << shift) | clique
        neighbors[y] = (6 << shift) | clique

    h, budget = [], []
    for u in range(full+1):
        f = sum(u & p == p for p in pairs)
        q = (clique & u == clique and all(u & p for p in pairs)
             or (full ^ u).bit_count() <= 1)
        h.append(f + int(q) + 2*(u == full))
        nc = (u & ~clique).bit_count() + bool(u & clique)
        boundary = 0
        for j in range(n):
            if u >> j & 1:
                boundary |= neighbors[j]
        best = 9*nc//2 - 2*(boundary & ~u).bit_count()
        for j in range(n):
            if u >> j & 1:
                best = max(best, budget[u ^ (1 << j)])
        budget.append(best)
        assert h[u] <= best
    for u in range(full+1):
        missing = [1 << j for j in range(n) if not (u >> j & 1)]
        for x in missing:
            assert h[u | x] >= h[u]
        for x, y in combinations(missing, 2):
            assert h[u | x] + h[u | y] <= h[u] + h[u | x | y]

    # Test even more than the demands require. For each possible primary
    # selection and three spares satisfying the two occupancy conditions,
    # search for an even set of distinct ends with an unpaired incidence.
    # For even m the choices use one attachment per copy, optionally
    # adding two terminals. Odd m allows one doubled copy or one terminal.
    sets = []
    for chosen in combinations(range(m + 3), m + (m % 2)):
        sets.append(chosen)
    if m % 2 == 0:
        sets.extend(combinations(range(m + 3), m + 2))
    groups = list(partitions(list(range(m+3))))
    seen = 0
    for prim in product(*[(2*i, 2*i+1) for i in range(m)]):
        for extra in combinations_with_replacement(range(n), 3):
            choices = prim + extra
            if len(set(choices)) < m+1 or (min(extra) >= 2*m and len(set(extra)) == 1):
                continue
            valid = []
            for idx in sets:
                ends = {choices[i] for i in idx}
                if len(ends) != len(idx):
                    continue
                copies = {v//2 for v in ends if v < 2*m}
                if len(copies) != m:
                    continue
                if m % 2 == 0 and len(idx) > m:
                    if any(choices[i] < 2*m for i in idx[m:]):
                        continue
                    if idx[:m] != tuple(range(m)):
                        continue
                valid.append(idx)
            for pairing in groups:
                for idx in valid:
                    paired = {i for pair in pairing if all(j in idx for j in pair)
                              for i in pair}
                    if len(paired) == len(idx):
                        continue
                    if m % 2 == 0 and len(idx) > m and paired != set(range(m)):
                        continue
                    break
                else:
                    raise AssertionError((choices, pairing))
                seen += 1
    print(f"m={m}: {full+1} subsets, {seen} grouped selections checked")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    check_paths()
    check(2)
    check(3)
