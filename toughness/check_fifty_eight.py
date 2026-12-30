"""Integer tests for fifty_eight.tex. Run from the repository root without -O."""

from collections import Counter
from itertools import product

from check_twenty_three import blocks, covers, eta, fan
from check_thirty_two import light_counts, oriented


def profiles(d):
    """Two missing choices. The only full ordinary cut is at d=34."""
    for h, a, b, k, c, x, y, u, v, r, s in sorted(set(oriented(d, 2))):
        m = h - k
        if d == 31 and h != 19:
            continue
        if min(a, b) == 41:  # solved separately
            continue
        if d == 34 and (r+s or min(a-k, b-m) <= c or min(a, b) < 46):
            continue
        for ia, ib in product(range(c-fan(x, u, k-r)+1), range(c-fan(y, v, m-s)+1)):
            p = c-ia-ib
            eu = c-ia-3*k+2*r+eta(x)+u
            ev = c-ib-3*m+2*s+eta(y)+v
            if min(p, eu-eta(a), ev-eta(b), a-k+r-c+ib, b-m+s-c+ia) < 0:
                continue
            profile = h, k, c, x, y, u, v, p, ia, ib
            if not r+s and not any(covers(profile, list(blocks(profile)))):
                continue
            for ra, rb, ea, eb in light_counts(profile, a, b, r, s):
                if d == 34 and ra+rb:
                    continue
                # An isolate in K[W] is extra or has its mate outside W.
                for i, j in product(range(ea+ra+1), range(eb+rb+1)):
                    small, large = sorted((a-i, b-j))
                    if 2*small < large+d+eta(large+i+j):
                        continue
                    if min(2*a-b+j-d-ev, 2*b-a+i-d-eu) >= 0:
                        yield profile, a, b, r, s, ra, rb, ea, eb, eu, ev
                        break  # count a profile once, regardless of the witnesses i,j


def large_deficit(d):
    """Relax M>=3 to three. Check the complete range of the reservation bounds."""
    count = Counter()
    for h, a, b, k, c, x, y, u, v, r, s in set(oriented(d, 3)):
        m = h-k
        f, g = fan(x, u, k, False), fan(y, v, m, False)
        if d == 34 and (min(a, b) < 46 or r+s or f > b-m or g > a-k):
            continue
        assert r == s == u == 0 and v <= 1
        assert all(fan(x, u, j, False) >= 3*j for j in range(1, k+1))
        assert all(fan(y, v, j, False) >= (3-v)*j for j in range(1, m+1))
        assert min(a-k-g, b-m-f) <= 3
        if d == 32:
            assert (h, k, c, a, x, f) == (20, 10, 33, 43, 33, 33)
            assert v == 0 or (b == 43 and y == 33 and fan(y, 0, m, False) == 33)
        if d == 33:
            assert not v
        if v and c-f > 1:
            assert d == 34 and a-k == g == c and d-h-3-eta(c) == 0
        count[h, k, v] += 1
    print(f'M >= 3, d={d}:', sorted(count.items()))
    assert sum(count.values()) == {32: 5, 33: 20, 34: 46}[d]


def small_outside(row, counts):
    """Only the two sinks of the extension lemma can give these increments."""
    profile, a, b, r, s, ra, rb, ea, eb, eu, ev = row
    h, k, c, x, y, u, v, p, ia, ib = profile
    m = h-k
    for da, db in ((1, 0), (0, 1), (1, 1)):
        na, nb = a+da, b+db
        if min(na, nb) < 46:
            continue
        assert not r+s
        # Full color excesses are at most the old excesses.
        if min(eu-eta(na), ev-eta(nb), eu-c+ia+3*k-eta(na-k),
               ev-c+ib+3*m-eta(nb-m)) < 0:
            continue
        if min(na-k-c, nb-m-c) <= 2 or min(na-k-c+ib, nb-m-c+ia) <= 3:
            assert ia <= 2 or all(fan(y, v, j) >= 3*j for j in range(1, m+1))
            counts[da, db, 'direct'] += 1
        else:
            assert (da, db, a, b, h, k, c, ia, ib, ra, rb, ea, eb) == (
                1, 1, 46, 46, 20, 10, 34, 1, 1, 0, 0, 2, 2)
            assert u == v == 0
            counts[da, db, 'exchange'] += 1


def two(d):
    count, outside = Counter(), Counter()
    narrow = 0
    missing_heavy = Counter()
    for row in profiles(d):
        profile, a, b, r, s, ra, rb, ea, eb, eu, ev = row
        h, k, c, x, y, u, v, p, ia, ib = profile
        m = h-k
        if r+s:
            missing_heavy[ia+ib] += 1
        if max(a, b) <= 49 and max(eu, ev) <= 12:
            narrow += 1
        if d == 31:
            assert (h, k, c, b, y, u, v, r, s, ib, ra, rb, eb) == (
                19, 9, 33, 43, 33, 0, 0, 0, 0, 0, 0, 0, 0)
            assert (a, ia) in product((43, 44), (3, 4))
            assert set(covers(profile, list(blocks(profile)))) == {(2, 0)}
        if d == 32:
            small_outside(row, outside)
        method = 'matching'
        if min(ea+ra, eb+rb) > 2:
            assert min(ea+ib-rb, eb+ia-ra) <= 3
            method = 'size'
        assert all(fan(x, u, j) >= 3*j for j in range(1, k-r+1))
        if all(fan(y, v, j) >= 3*j for j in range(1, m-s+1)):
            count[method, 'triples'] += 1
        elif ia <= 2:
            count[method, 'pairs'] += 1
        else:
            assert (d, h, k, c, a, b, ib, r, s, ra, rb, ea, eb) == (
                33, 22, 10, 37, 47, 49, 0, 0, 0, 0, 0, 0, 0)
            count[method, 'separate'] += 1
    print(f'M = 2, d={d}:', sorted(count.items()), 'total', sum(count.values()),
          'with the 58-terminal filters', narrow)
    assert sum(count.values()) == {31: 4, 32: 577, 33: 517, 34: 155}[d]
    assert narrow == {31: 4, 32: 95, 33: 82, 34: 11}[d]
    print('Heavy outside W, by number of isolates:', sorted(missing_heavy.items()))
    assert missing_heavy == {32: {0: 3}, 33: {0: 6, 1: 10, 2: 10, 3: 6, 4: 4}}.get(d, {})
    if d == 32:
        print('Small outside sets:', sorted(outside.items()))
        assert outside == {(1, 0, 'direct'): 274, (0, 1, 'direct'): 212,
                           (1, 1, 'direct'): 181, (1, 1, 'exchange'): 1}


def heavy_minimum():
    """No upper bound on q. The linear estimate takes over at d=37."""
    print('d, lower bound on M, distinct rows, minimum heavy count in W on either side')
    for d in range(31, 37):
        for delta in (2, 3):
            rows = set(oriented(d, delta))
            if (d, delta) == (31, 2):
                rows = {row for row in rows if row[0] == 19}
            low = min(min(k-r, h-k-s) for h, a, b, k, c, x, y, u, v, r, s in rows)
            print(d, delta, len(rows), low)
            assert low >= 9


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    for d in range(31, 35):
        two(d)
        if d >= 32:
            large_deficit(d)
    heavy_minimum()
