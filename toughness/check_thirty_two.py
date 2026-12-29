"""Necessary parameter tests in thirty_two.tex. Run without -O from the repo root."""

from collections import Counter
from itertools import product

from check_twenty_three import blocks, covers, cuts, eta, fan
from check_thirty_one import exceptional


def oriented(d, deficit):
    for h, a, b, k, c, x, y, u, v, r, s in cuts(d, deficit):
        if k > h-k or (k == h-k and (s > r or (r == s and u > v))):
            a, b, k, x, y, u, v, r, s = b, a, h-k, y, x, v, u, s, r
        yield h, a, b, k, c, x, y, u, v, r, s


def larger(d):
    counts = Counter()
    assert not list(cuts(d, 5))
    for delta in (3, 4):
        for h, a, b, k, c, x, y, u, v, r, s in oriented(d, delta):
            counts[delta, h] += 1
            assert (k, u, r, s) == (h-10, 0, 0, 0)
            if h == 19:
                assert delta == 3 and d == 31 and v == 0
                assert (a, b) in ((41, 41), (42, 41), (42, 42), (42, 43))
                possibilities = []
                for na, nb in product(range(41, a+1), range(41, b+1)):
                    small, large = sorted((na, nb))
                    isolated = a+b-na-nb
                    if 2*small >= large+d+eta(large+isolated):
                        possibilities.append((na, nb, 2*(a+b)-na-nb-d))
                expected = {(41, 41): [(41, 41, 51)], (42, 41): [],
                            (42, 42): [(42, 42, 53)], (42, 43): [(42, 42, 55)]}
                assert possibilities == expected[a, b]
                if a == b:
                    assert 2*a-d == d+2*eta(a)
                if b == 43:
                    assert c == 33 and fan(y, v, 10, False) == 33
                    assert d-h-delta-eta(c) == 1 and 42-10 == c-1
                if a == b == 41:
                    assert c == 32 and fan(y, v, 10, False) == 32
                continue
            assert (h, c, x) == (20, 33, 33)
            assert a <= 43 and fan(x, u, 10, False) == 33
            assert fan(y, v, 10, False) >= 31
            assert v == 0 or (v == 1 and b <= 43 and y == 33)
            assert all(fan(y, v, j, False) >= (2 if v else 3)*j
                       for j in range(1, 11))
    return counts


def profiles(d):
    """Isolate, side, and block bounds. Keep multiplicities of oriented rows."""
    for h, a, b, k, c, x, y, u, v, r, s in oriented(d, 2):
        m = h-k
        if d == 32 and (r+s or min(a-k, b-m) <= c):
            continue
        for ia, ib in product(range(c-fan(x, u, k-r)+1),
                              range(c-fan(y, v, m-s)+1)):
            p = c-ia-ib
            eu = c-ia-3*k+2*r+eta(x)+u
            ev = c-ib-3*m+2*s+eta(y)+v
            if min(p, eu-eta(a), ev-eta(b), a-k+r-c+ib, b-m+s-c+ia) < 0:
                continue
            profile = h, k, c, x, y, u, v, p, ia, ib
            options = []
            if not r+s:
                options = list(blocks(profile))
                if not any(covers(profile, options)):
                    continue
                if (h, c) == (18, 32):
                    exceptional(profile, options)
                    continue
            yield profile, options, a, b, r, s


def light_counts(profile, a, b, r, s):
    h, k, c, x, y, u, v, p, ia, ib = profile
    m = h-k
    ma = min(ia, p+ia-fan(y, v, m-s))
    mb = min(ib, p+ib-fan(x, u, k-r))
    for ra, rb in product(range(ma+1), range(mb+1)):
        if a < k+c-r-rb or b < m+c-s-ra:
            continue
        ea, eb = a-k+r-c+rb, b-m+s-c+ra
        if eta(c+ea) <= eta(x)+u and eta(c+eb) <= eta(y)+v:
            yield ra, rb, ea, eb


def two(d):
    counts = Counter()
    for profile, options, a, b, r, s in profiles(d):
        h, k, c, x, y, u, v, p, ia, ib = profile
        m = h-k
        first = all(fan(x, u, j) >= 3*j for j in range(1, k+1)) and not r
        second = all(fan(y, v, j) >= 3*j for j in range(1, m+1)) and not s
        for ra, rb, ea, eb in light_counts(profile, a, b, r, s):
            if d == 32 and ra+rb:
                continue
            counts[h, c] += 1
            if d == 32:
                assert first and second
                assert min(ea, eb) <= 1 or min(ea+ib, eb+ia) <= 3
                continue
            if h == 18:
                assert c == 33 and x == y == c and u == v == 0
                assert set(covers(profile, options)) == {(2, 0)}
                for i, j, z, la, lb in options:
                    if (k-i, m-j, p-z, ia-la, ib-lb) in options:
                        assert fan(33, 0, max(i, j)) == z+la+lb
                continue
            if d in (h+2+eta(c), h+3+eta(c)):
                assert (first and (second or ia == 0)) or (second and ib == 0)
                if d == h+2+eta(c):
                    continue
                assert c % 4 == 1 or ea+eb == 0
            if r+s:
                assert d == 31 and (h, k, c, r, s) == (20, 10, 33, 1, 0)
                assert (x, y, u, v, ib, a, b) == (33, 33, 0, 0, 0, 42, 43)
                continue
            assert min(ea, eb) == 0
            assert set(covers(profile, options)) <= {(2, 0), (2, 1)}
            if (2, 1) in set(covers(profile, options)):
                for left, right in product(options, repeat=2):
                    i, j, z, la, lb = left
                    ii, jj, zz, aa, bb = right
                    if (i+ii, j+jj) != (k, m):
                        continue
                    unused = p-z-zz, ia-la-aa, ib-lb-bb
                    if min(unused) >= 0 and sum(unused) == 1:
                        assert la == bb == 0 or lb == aa == 0
            if d == 30:
                assert h == 19 and k == 9
                side_a = ea == 0 and x == c and u == 0
                side_b = eb == 0 and y == c and v == 0
                assert side_a or side_b
                assert c == 33 or (c == 32 and side_a and ib == ea == eb == 0)
            else:
                assert d == 31 and h in (19, 20) and c in (32, 33)
                if h == 19:
                    assert first and second
    return counts


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so all assertions are checked")
    for d in (30, 31, 32):
        print("d =", d, "raw rows for lower bounds 2,3,4,5:",
              [sum(1 for _ in cuts(d, delta)) for delta in range(2, 6)])
        if d >= 31:
            print("M >= 3 by (lower bound, h):", sorted(larger(d).items()))
        print("M = 2 by (h, c):", sorted(two(d).items()))


if __name__ == "__main__":
    main()
