"""Finite cut checks for thirty_one.tex. Run python3 toughness/check_thirty_one.py.

Only necessary inequalities are tested. All quantities are integers.
"""

from collections import Counter
from itertools import product

from check_twenty_three import blocks, covers, cuts, eta, fan


def exceptional(profile, options):
    """The two complementary blocks in the 32-component case."""
    h, k, c, x, y, u, v, p, ia, ib = profile
    assert (k, x, y, u, v) == (9, 32, 32, 0, 0)
    assert set(covers(profile, options)) == {(2, 0)}
    for i, j, z, la, lb in options:
        if (9-i, 9-j, p-z, ia-la, ib-lb) not in options:
            continue
        assert sorted((i, j)) == [4, 5] and z + la + lb == 16
        assert fan(32, 0, 5) == 16


def full_cut():
    """No upper bound on t. Here q=d=31 implies W=D."""
    assert not list(cuts(31, 4))
    large_rows = list(cuts(31, 3))
    for h, a, b, k, c, x, y, u, v, r, s in large_rows:
        if k > h-k or (k == h-k and u > v):
            a, b, k, x, y, u, v = b, a, h-k, y, x, v, u
        assert r+s == 0 and u == 0 and k == h-10
        assert all(fan(x, u, j, False) >= 3*j for j in range(1, k+1))
        if h == 19:
            assert v == 0 and a-k-fan(y, v, 10, False) <= 1
        else:
            assert h == 20 and a <= 43 and c == 33
            assert fan(x, u, 10, False) == 33 and fan(y, v, 10, False) >= 31
            assert v == 0 or (v == 1 and b <= 43)
        assert all(fan(y, v, j, False) >= (2 if v else 3)*j
                   for j in range(1, 11))

    stats = Counter()
    for h, a, b, k, c, x, y, u, v, r, s in cuts(31, 2):
        if r+s or min(a-k, b-h+k) <= c:
            continue
        if k > h-k:
            a, b, k, x, y, u, v = b, a, h-k, y, x, v, u
        for ia, ib in product(range(c-fan(x, u, k)+1),
                              range(c-fan(y, v, h-k)+1)):
            profile = h, k, c, x, y, u, v, c-ia-ib, ia, ib
            if not any(covers(profile, list(blocks(profile)))):
                continue
            assert u == v == 0
            assert min(a-k-c, b-h+k-c) <= 1 or min(a-k-c+ib, b-h+k-c+ia) <= 3
            stats[h, k, c] += 1
    print("Full cut at d=31, M>=3:", len(large_rows), "M=2:", sorted(stats.items()))
    assert len(large_rows) == 25
    assert stats == {(20, 9, 36): 5, (20, 10, 34): 11, (20, 10, 36): 9}


def proper_cuts(d):
    """Count the light vertices outside the matching, as in thirty.tex."""
    totals = Counter()
    for h, a, b, k, c, x, y, u, v, r, s in cuts(d, 2):
        if k > h-k or (k == h-k and s):
            a, b, k, x, y, u, v, r, s = b, a, h-k, y, x, v, u, s, r
        m = h-k
        for ia, ib in product(range(c-fan(x, u, k-r)+1),
                              range(c-fan(y, v, m-s)+1)):
            p = c-ia-ib
            eu = c-ia-3*k+2*r+eta(x)+u
            ev = c-ib-3*m+2*s+eta(y)+v
            if min(p, eu-eta(a), ev-eta(b), a-k+r-c+ib, b-m+s-c+ia) < 0:
                continue
            if r+s:
                assert d == 30 and (h, k, c, r, s) == (20, 10, 33, 1, 0)
                assert (x, y, u, v, ib) == (33, 33, 0, 0, 0)
                assert a in (42, 43) and b == 43
                totals['outside heavy'] += 1
                continue
            profile = h, k, c, x, y, u, v, p, ia, ib
            options = list(blocks(profile))
            sizes = set(covers(profile, options))
            if not sizes:
                continue
            if h == 18 and c == 32:
                exceptional(profile, options)
                continue
            assert sizes <= {(2, 0), (2, 1)}

            def missing(part):
                i, j, z, la, lb = part
                return min(la, z+la-fan(y, v, j)), min(lb, z+lb-fan(x, u, i))

            for first, second in product(options, repeat=2):
                i, j, z, la, lb = first
                ii, jj, zz, aa, bb = second
                if (i+ii, j+jj) != (k, m):
                    continue
                left = p-z-zz, ia-la-aa, ib-lb-bb
                if min(left) < 0:
                    continue
                ma, mb = missing(first)
                na, nb = missing(second)
                high_a = min(ma+na+left[1], c-ib-fan(y, v, m))
                high_b = min(mb+nb+left[2], c-ia-fan(x, u, k))
                for ra, rb in product(range(high_a+1), range(high_b+1)):
                    ea, eb = a-k-c+rb, b-m-c+ra
                    if min(ea, eb) < 0:
                        continue
                    if eta(c+ea) > eta(x)+u or eta(c+eb) > eta(y)+v:
                        continue
                    assert min(ea, eb) == 0
                    if sum(left):
                        assert (la == bb == 0) or (lb == aa == 0)
                    totals['two blocks'] += 1
                    if d == 29:
                        assert all(fan(x, u, l) >= 3*l for l in range(1, k+1))
                        assert all(fan(y, v, l) >= 3*l for l in range(1, m+1))
                        assert ra+rb <= 1 and ea+eb <= 2
                        assert (h, c) in ((18, 33), (19, 32), (19, 33))
                        if h == 18:
                            assert ra+rb+ea+eb == 0
                            assert la*lb == aa*bb == 0
                            assert (x, y, u, v, sum(left)) == (33, 33, 0, 0, 0)
                            for si, sj, sz, sa, sb in (first, second):
                                assert fan(33, 0, max(si, sj)) == sz+sa+sb
                        if ea+eb:
                            assert c == 33 and h == 19
    assert totals == ({'two blocks': 174} if d == 29 else
                      {'two blocks': 190, 'outside heavy': 9})
    print('Proper cut', d, sorted(totals.items()))



def main():
    if not __debug__:
        raise RuntimeError("Run without -O so all assertions are checked")
    print("d    M>=3   M=2")
    for d, expected in enumerate(((2, 74), (0, 89), (5, 119), (25, 189)), start=28):
        rows = list(cuts(d, 3))
        count = len(list(cuts(d, 2)))
        assert (len(rows), count) == expected
        assert not list(cuts(d, 4))
        print(f"{d:2} {len(rows):6} {count:5}")
        if d == 30:
            for h, a, b, k, c, x, y, u, v, r, s in rows:
                if k > h-k:
                    a, b, k = b, a, h-k
                assert (h, a, k, c, x, y) == (19, 42, 9, 33, 33, 33)
                assert 40 <= b <= 43 and u == v == r == s == 0
                assert fan(y, v, 10, False) == 33
    proper_cuts(29)
    proper_cuts(30)
    full_cut()


if __name__ == "__main__":
    main()
