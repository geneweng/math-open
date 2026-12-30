"""Verify the necessary integer bounds in thirty_three.tex from the repository root."""

from collections import Counter
from itertools import product

from check_twenty_three import blocks, covers, cuts, eta, fan
from check_thirty_two import light_counts, oriented


def large_deficit(d):
    """All tests for M at least three, using the lower bounds 3, 4 and 5."""
    assert not any(cuts(d, 5))
    counts = Counter()
    for delta in (3, 4):
        for h, a, b, k, c, x, y, u, v, r, s in oriented(d, delta):
            counts[delta, h] += 1
            assert r == s == u == 0
            if d == 32:
                assert (h, k, c, a, x) == (20, 10, 33, 43, 33)
                assert v == 0 or (v == 1 and b == 43 and y == 33)
                assert fan(x, 0, k, False) == 33
                assert not v or fan(y, 0, h-k, False) == 33
                assert fan(y, v, h-k, False) >= 31
                assert all(fan(y, v, j, False) >= (3-v)*j for j in range(1, h-k+1))
            else:
                assert d == 33 and delta == 3 and h == 21 and k == 10 and v == 0
                assert a-k-fan(y, 0, h-k, False) <= 1
    return counts


def profiles(d):
    """Use the full-cut restriction only at 33. A proper cut may miss mates."""
    for h, a, b, k, c, x, y, u, v, r, s in oriented(d, 2):
        m = h-k
        if d == 31 and h != 19:  # Corollary 6 of thirty_two
            continue
        if d == 33 and (r+s or min(a-k, b-m) <= c):
            continue
        for ia, ib in product(range(c-fan(x, u, k-r)+1),
                              range(c-fan(y, v, m-s)+1)):
            p = c-ia-ib
            eu = c-ia-3*k+2*r+eta(x)+u
            ev = c-ib-3*m+2*s+eta(y)+v
            if min(p, eu-eta(a), ev-eta(b), a-k+r-c+ib, b-m+s-c+ia) < 0:
                continue
            profile = h, k, c, x, y, u, v, p, ia, ib
            options = [] if r+s else list(blocks(profile))
            if not r+s and not any(covers(profile, options)):
                continue
            for ra, rb, ea, eb in light_counts(profile, a, b, r, s):
                if d == 33 and ra+rb:
                    continue
                yield profile, options, r, s, ra, rb, ea, eb


def gap_two(profile, options, ea, eb):
    """Check all block conditions for Proposition 3 of thirty_two."""
    h, k, c, x, y, u, v, p, ia, ib = profile
    assert h == 19 and k == 9 and c in (32, 33)
    assert set(covers(profile, options)) <= {(2, 0), (2, 1)}
    for left, right in product(options, repeat=2):
        i, j, z, la, lb = left
        ii, jj, zz, aa, bb = right
        if (i+ii, j+jj) != (k, h-k):
            continue
        unused = p-z-zz, ia-la-aa, ib-lb-bb
        if min(unused) >= 0 and sum(unused) == 1:
            assert la == bb == 0 or lb == aa == 0
    first = ea == 0 and x == c and u == 0
    second = eb == 0 and y == c and v == 0
    assert first or second
    if c == 32:
        assert first and eb == ib == 0


def two(d):
    counts = Counter()
    steps = Counter()
    for profile, options, r, s, ra, rb, ea, eb in profiles(d):
        h, k, c, x, y, u, v, p, ia, ib = profile
        counts[h, c] += 1
        if d == 31:
            assert r == s == 0
            gap_two(profile, options, ea, eb)
            steps['gap two'] += 1
            continue
        assert r == 0 and all(fan(x, u, j) >= 3*j for j in range(1, k+1))
        if s:
            assert (d, h, c, s, ia, ib) == (32, 21, 33, 1, 0, 0)
        # The matching in W misses the extra vertices and the stranded isolates.
        assert min(ea+ra, eb+rb) <= 1 or min(ea+ib-rb, eb+ia-ra) <= 3
        if not s and all(fan(y, v, j) >= 3*j for j in range(1, h-k+1)):
            steps['triples'] += 1
        else:
            assert ia <= 2
            steps['pairs on one side'] += 1
    print('M = 2 by proof step:', sorted(steps.items()))
    return counts


def check_local_components():
    """Sanity check the local bounds in Theorem 7 in quarter units."""
    # When p=R=1, both strict inequalities would imply z < 16/3.
    assert not any(3*z < 4*m and 5*m < 3*z+4
                   for z in range(1, 6) for m in range(2, 6))
    for z in range(1, 51):
        assert max(6*z-8, 5-3*z) >= 0  # R=0, nontrivial star
        for m in range(2, 51):
            for p in range(min(m//2, z)+1):
                # alpha+w increases with R, beta+w is independent of R.
                least_r = 2*p if p >= 2 else 1
                if least_r <= z:
                    assert max(6*z-8*m+4*(least_r-p), 5*m-3*z-4*p) >= 0


def main():
    if not __debug__:
        raise RuntimeError('Run without -O so all assertions are checked')
    check_local_components()
    expected = {31: [189, 25, 0, 0], 32: [238, 6, 1, 0], 33: [341, 24, 0, 0]}
    for d in expected:
        raw = [sum(1 for _ in cuts(d, delta)) for delta in range(2, 6)]
        print('d =', d, 'rows for lower bounds 2,3,4,5:', raw)
        assert raw == expected[d]
        if d >= 32:
            print('Larger deficits by (lower bound, h):', sorted(large_deficit(d).items()))
        counts = two(d)
        print('M = 2 by (h, c):', sorted(counts.items()))
        print('Total:', sum(counts.values()))


if __name__ == '__main__':
    main()
