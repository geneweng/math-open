"""Reproduce the integer tables in twenty.tex with Python 3.

The ranges are necessary inequalities for cuts, not a graph enumeration.
Run from the repository root with python3 toughness/check_twenty.py.
"""

from collections import Counter, defaultdict
from itertools import product


def eta(n):
    return (n + 2) // 4


def lower(d):
    return (4 * d + 1) // 3


def spread(base, cost, j):
    if j == 0:
        return 0
    return max(3, 3 * j - 2 * cost + eta(base + j - cost) - eta(base))


def initial(d):
    """Return (h,a,b,k,c,m_U,m_V,beta_U,beta_V) for the smallest cut."""
    m = lower(d)
    for h in range(d - 1):
        for a in range(m, 5 * h - 6 - m + 1):
            for b in range(a, 5 * h - 6 - a + 1):
                c_min = h + (eta(a) + eta(b) + 3) // 2
                for c in range(c_min, 4 * (d - h - 2) + 2):
                    excess = d - h - 2 - eta(c)
                    for k in range(h + 1):
                        x, y = max(a - k, c - excess), max(b - h + k, c - excess)
                        budget = h - 2 - eta(x) - eta(y)
                        if budget < 0:
                            continue
                        if budget > 1:
                            raise AssertionError((d, h, a, b, c, k, budget))
                        for u in range(budget + 1):
                            v = budget - u
                            f, g = spread(x, u, k), spread(y, v, h - k)
                            if max(f, g) > c:
                                continue
                            if not budget and (f > b - h + k or g > a - k):
                                continue
                            yield h, a, b, k, c, x, y, u, v


def blocks(row):
    h, a, b, k, c, x, y, u, v = row
    if k > h - k:
        k, x, y, u, v = h - k, y, x, v, u
    f, g = spread(x, u, k), spread(y, v, h - k)
    if max(c - f, c - g) > 2:
        raise AssertionError(row)
    for ra, rb in product(range(c - f + 1), range(c - g + 1)):
        p = c - ra - rb
        for i, j in product(range(k + 1), range(h - k + 1)):
            if not i + j:
                continue
            H = h - i - j
            lo = max(0, spread(x, u, i) - rb, spread(y, v, j) - ra)
            hi = p - max(0, spread(x, u, k - i) - rb,
                         spread(y, v, h - k - j) - ra)
            for z, l in product(range(lo, hi + 1), range(ra + rb + 1)):
                C = c - z - l
                m = lower(H + 1 + eta(C))
                if 2 * m > 5 * H - 2 or 2 * C < 2 * H + 1 + 2 * eta(m):
                    continue
                if H < 1 + 2 * eta(C):
                    continue
                yield i, j, z + l


def matching_bounds(d):
    """Two lower bounds on the induced matching, rounded up."""
    m = lower(d)
    for h in range(d - 1):
        for a in range(m, 5 * h - 6 - m + 1):
            for b in range(a, 5 * h - 6 - a + 1):
                n, E = a + b, eta(a) + eta(b)
                for c in range(h + 1 + (E + 1) // 2, 4 * (d - h - 2) + 2):
                    loss = d - 2 - h - eta(c)
                    for I in range((3 * n - 8 * d + 2) // 5 + 1):
                        B = min((5 * h - n - I - 6) // 4, h - 2 - 2 * eta(c - loss))
                        if B < 0:
                            continue
                        twice = 5 * h + 4 + 3 * E + 2 * d - 2 * n - 5 * B - 4 * I - loss
                        four = 4 * (2 * h + 2 + I - c) + n + I - 2 - 5 * B
                        yield max((twice + 1) // 2, (four + 3) // 4)


def weak(n):
    return max(0, (n - 1) // 4)


def clique_rows(delta, omitted=0, limit=19):
    """Take deficit at least delta, at least omitted missed joint terminals.

    For omitted=-1 the auxiliary set misses a clique vertex, with at
    least one such vertex not joint. This costs two in the side budget.
    """
    for d in range(2 * delta, limit + 1):
        m = max(d, (4 * d - 2) // 3)
        for h in range(delta, d - delta + 1):
            cap = 5 * h - 4 * delta + 8
            for a in range(m, cap - m + 1):
                for b in range(a, cap - a + 1):
                    E = max(1, weak(a)) + max(1, weak(b))
                    for c in range(h + (delta + E + 1) // 2, 4 * (d - delta - h) + 5):
                        D = d - delta - h - weak(c)
                        if omitted and d < h + delta + max(0, omitted) + (c + 8) // 4:
                            continue
                        for k in range(h + 1):
                            x, y = max(a - k, c - D), max(b - h + k, c - D)
                            B = h - delta - weak(x) - weak(y)
                            if B < (2 if omitted == -1 else 0):
                                continue
                            row = d, h, a, b, k, c, B
                            if B >= 2:
                                yield row
                                continue
                            for u in range(B + 1):
                                v = B - u
                                f = 3 * k - 2 * u + weak(x + k - u) - weak(x)
                                g = 3 * (h - k) - 2 * v + weak(y + h - k - v) - weak(y)
                                if max(f, g) > c:
                                    continue
                                if not B and (f > b - h + k or g > a - k):
                                    continue
                                yield row


def check_clique():
    small = [r for r in clique_rows(2) if r[2] + r[3] <= 16]
    print('Small clique-deletion cases', small)
    if small != [(4, 2, 5, 5, 1, 4, 0), (7, 4, 8, 8, 2, 6, 0)]:
        raise AssertionError(small)
    for args, expected in [
        ((4, 0), {}), ((2, -1), {}), ((2, 2), {}),
        ((2, 1), {(16, 8, 0): 3, (19, 10, 0): 12}),
        ((3, 0), {(16, 9, 0): 2, (18, 11, 0): 5, (19, 11, 0): 7,
                  (19, 12, 0): 6, (19, 12, 1): 12}),
    ]:
        counts = Counter((d, h, B) for d, h, a, b, k, c, B in clique_rows(*args))
        print('Clique cut', args, 'by (d, h, B)', dict(counts))
        if counts != expected:
            raise AssertionError((args, counts))
    for args, expected in [
        ((3, -1, 23), {}), ((3, 1, 23), {}),
        ((4, 0, 23), {20: 1, 23: 6}),
    ]:
        counts = Counter(row[0] for row in clique_rows(*args))
        print('Extended clique cut', args, 'by d', dict(counts))
        if counts != expected:
            raise AssertionError((args, counts))


def run():
    table = defaultdict(set)
    counts = Counter()
    for d in (20, 21, 22):
        for row in initial(d):
            h, a, b, k, c, x, y, u, v = row
            counts[d, h, c] += 1
            table[d, h, c].update(blocks(row))
            if h == 13:
                if (u, v) != (int(k == 7), int(k == 6)):
                    raise AssertionError(row)
            elif u + v:
                raise AssertionError(row)
    print('d h c | rows | (i, j, number of components removed)')
    for key, rows in sorted(table.items()):
        print(*key, '|', counts[key], '|', *sorted(rows))
    expected = {
        (20, 12, 20): {(2, 2, 7)},
        (20, 12, 21): {(1, 1, 4), (1, 1, 5), (2, 2, 8)},
        (20, 13, 21): {(2, 3, 8)},
        (22, 14, 22): {(1, 1, 3), (2, 2, 6), (3, 3, 9)},
        (22, 14, 23): {(1, 1, 3), (1, 1, 4), (2, 2, 6), (2, 2, 7), (3, 3, 10)},
        (22, 14, 24): {(1, 1, 3), (1, 1, 4), (1, 1, 5), (2, 2, 7), (2, 2, 8), (3, 3, 11)},
        (22, 14, 25): {(1, 1, 4), (1, 1, 5), (1, 1, 6), (2, 2, 8), (2, 2, 9), (3, 3, 12)},
    }
    if table != expected:
        raise AssertionError(table)
    values = [min(matching_bounds(d)) for d in range(23, 34)]
    print('Induced matching for d=23,...,33', values)
    if values != [21, 21, 22, 23, 22, 22, 25, 25, 25, 27, 26]:
        raise AssertionError(values)
    check_clique()


if __name__ == '__main__':
    run()
