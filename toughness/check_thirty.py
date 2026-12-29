"""Integer tests in thirty.tex. Run python3 toughness/check_thirty.py."""

from collections import Counter
from itertools import product

from check_twenty_three import blocks, covers, cuts, eta, fan, profiles


def check_full():
    large = list(cuts(30, 3))
    assert len(large) == 5
    for h, a, b, k, c, x, y, u, v, r, s in large:
        if k == 10:
            a, b, k = b, a, h - k
        assert (h, a, k, c, x, y, u, v, r, s) == (19, 42, 9, 33, 33, 33, 0, 0, 0, 0)
        assert 40 <= b <= 43
    print("Full cut, M>=3:", len(large), "rows before the collision test")
    rows = []
    for row in cuts(30, 2):
        h, a, b, k, c, x, y, u, v, r, s = row
        if r + s == 0 and min(a - k, b - h + k) > c:
            rows.append(row)
    cases = set(profiles(rows))
    assert not any(list(covers(case, list(blocks(case)))) for case in cases)
    print("Full cut, M=2: rows, profiles, covers", len(rows), len(cases), 0)


def proper():
    rows = list(cuts(29, 2))
    assert all(r == s == 0 for *_, r, s in rows)
    totals = Counter()
    for row in rows:
        h, a, b, k, c = row[:5]
        if k > h - k:
            a, b = b, a
        for case in profiles([row]):
            options = list(blocks(case))
            sizes = set(covers(case, options))
            if not sizes:
                continue
            assert sizes <= {(2, 0), (2, 1)}
            h, k, c, x, y, u, v, p, ra, rb = case

            def missing(part):
                i, j, z, la, lb = part
                return min(la, z + la - fan(y, v, j)), min(lb, z + lb - fan(x, u, i))

            for first, second in product(options, repeat=2):
                i, j, z, la, lb = first
                ii, jj, zz, aa, bb = second
                if (i + ii, j + jj) != (k, h - k):
                    continue
                left = p - z - zz, ra - la - aa, rb - lb - bb
                if min(left) < 0:
                    continue
                ma, mb = missing(first)
                na, nb = missing(second)
                high_a = min(ma + na + left[1], c - rb - fan(y, v, h - k))
                high_b = min(mb + nb + left[2], c - ra - fan(x, u, k))
                for ia, ib in product(range(high_a + 1), range(high_b + 1)):
                    ea, eb = a - k - c + ib, b - h + k - c + ia
                    if min(ea, eb) < 0:
                        continue
                    if eta(c + ea) > eta(x) + u or eta(c + eb) > eta(y) + v:
                        continue
                    assert min(ea, eb) == 0
                    if sum(left):
                        assert sorted([(i, j, z + la + lb, lb == 0),
                                       (ii, jj, zz + aa + bb, bb == 0)]) == [
                                           (3, 4, 12, True), (6, 6, 20, False)]
                        assert la * lb == aa * bb == 0
                    totals[h, c, sum(left)] += 1
    print("Proper cut, ordered rows by h, c, unused:", sorted(totals.items()))


if __name__ == "__main__":
    check_full()
    proper()
