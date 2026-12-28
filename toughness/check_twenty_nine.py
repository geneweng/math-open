"""Check the block counts in twenty_nine.tex. Run from the repository root
with python3 toughness/check_twenty_nine.py. No external dependencies.
"""
from collections import Counter

from check_twenty_three import blocks, covers, cuts, fan, profiles


def check():
    large = list(cuts(28, 3))
    assert large == [(17, 37, 37, k, 29, 37-k, 20+k, 0, 0, 0, 0)
                     for k in (8, 9)]
    rows = list(cuts(28, 2))
    assert all(r == s == 0 for *_, r, s in rows)
    cases = set(profiles(rows))
    survivors = Counter()
    parts = set()
    for case in sorted(cases):
        options = list(blocks(case))
        sizes = set(covers(case, options))
        if not sizes:
            continue
        assert sizes == {(2, 0)}
        h, k, c, x, y, u, v, p, ra, rb = case
        assert h == 18 and x == y == c and u == v == 0
        survivors[k, c] += 1
        # Recover every decomposition instead of just its size.
        found = False
        for i, j, z, la, lb in options:
            if (k-i, h-k-j, p-z, ra-la, rb-lb) not in options:
                continue
            found = True
            n = z + la + lb
            f, g = fan(x, u, i), fan(y, v, j)
            assert max(f, g) == n
            assert (f == n and la == 0) or (g == n and lb == 0)
            parts.add((c, min(i, j), max(i, j), n, max(f, g)))
        assert found
    print("M>=3:", len(large), " M=2:", len(rows), " profiles:", len(cases))
    print("Profiles with covers by (k,c):", sorted(survivors.items()))
    print("c   smaller   larger   components   larger fan")
    for row in sorted(parts):
        print(*row)
    assert survivors == {(8, 33): 5, (9, 32): 9, (9, 33): 9}
    assert parts == {(32, 4, 5, 16, 16), (33, 3, 4, 13, 13), (33, 5, 6, 20, 20)}


def small_sides():
    """Limit the smaller color to 41, and the larger to 45 (41 for d=31)."""
    counts = {28: (61, 165), 29: (47, 135), 30: (30, 119), 31: (7, 34)}
    for d in range(28, 32):
        limit = 41 if d == 31 else 45
        large = [row for row in cuts(d, 3) if row[1] <= 41 and row[2] <= limit]
        if d == 29:
            assert not large
        if d == 30:
            assert large == [(19, a, 42, 10, 33, 33, 33, 0, 0, 0, 0)
                             for a in (40, 41)]
        if d == 31:
            assert large == [
                (19, 41, 41, 9, 32, 32, 31, 0, 0, 0, 0),
                (19, 41, 41, 10, 32, 31, 32, 0, 0, 0, 0),
                (20, 41, 41, 10, 33, 33, 33, 0, 1, 0, 0),
                (20, 41, 41, 10, 33, 33, 33, 1, 0, 0, 0),
            ]
        rows = []
        for row in cuts(d, 2):
            h, a, b, k, c = row[:5]
            sizes = sorted((max(a, k+c), max(b, h-k+c)))
            if sizes[0] <= 41 and sizes[1] <= limit:
                rows.append(row)
        assert all(r == s == 0 for *_, r, s in rows)
        cases = set(profiles(rows))
        result = Counter()
        for case in cases:
            sizes = set(covers(case, list(blocks(case))))
            if sizes:
                assert sizes == {(2, 0)}
                result[case[:3]] += 1
        print("d, rows, profiles, survivors:", d, len(rows), len(cases), result)
        assert (len(rows), len(cases)) == counts[d]
        expected = {(18, 9, 32): 9}
        if d != 31:
            expected[18, 8, 33] = 5
        if d in (29, 30):
            expected[19, 9, 32] = 1
        assert result == expected


if __name__ == "__main__":
    check()
    small_sides()
