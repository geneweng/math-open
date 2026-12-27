"""Reproduce the finite inequalities in toughness/nineteen.tex.

Run from the repository root with python3 toughness/check_nineteen.py.
No graph generation, numerical optimization, or external packages are used.
"""

from itertools import product

if __package__:
    from .check_sixteen import eta, first, lower
else:
    from check_sixteen import eta, first, lower


def fan(n, j):
    return 3 * j + eta(n - 6 + j) - eta(n - 6)


def shapes(a, b):
    # p pairs, u and v unpaired vertices seeing a heavy vertex,
    # z further unpaired vertices. The component count is at most 21.
    for p in range(22):
        for u, v in product(range(22 - p), repeat=2):
            if p + u < fan(b, 6) or p + v < fan(a, 6):
                continue
            if p + u + v > min(a, b) - 6:
                continue
            for z in range(22 - p - u - v):
                if 2 * (p + u + v) + z <= a + b - 12:
                    yield p, u, v, z


def blocks(a, b, p, u, v, z, exception=0):
    # i, j are the numbers of heavy vertices removed on the two sides.
    # k counts ordinary (nonexceptional) pairs removed in full. l counts
    # unpaired vertices removed, w counts whole exceptional pairs removed.
    # The exceptional pair has an A end without any heavy neighbor.
    for i, j in product(range(7), repeat=2):
        if not i + j:
            continue
        h = 12 - i - j
        for k in range(p + 1 - exception):
            if k + v + exception < fan(a, i) or k + u < fan(b, j):
                continue
            if p - k + v < fan(a, 6 - i) or p - k - exception + u < fan(b, 6 - j):
                continue
            for l, w in product(range(u + v + z + 1), range(exception + 1)):
                c = p + u + v + z - k - l - w
                m = lower(h + 1 + eta(c))
                if 2 * m > 5 * h - 2 or h < 1 + 2 * eta(c):
                    continue
                if 2 * c < 2 * h + 1 + 2 * eta(m):
                    continue
                yield i, j, k, l, w


def earlier_blocks(c, s):
    """The pure matched cases of the earlier paper, with s heavy per side."""
    def spread(j):
        return 3 * j + eta(c + j) - eta(c)

    if spread(s) != c:
        raise AssertionError((c, s))
    for i, j in product(range(s + 1), repeat=2):
        if not i + j:
            continue
        h = 2 * s - i - j
        for k in range(max(spread(i), spread(j)),
                       c + 1 - max(spread(s - i), spread(s - j))):
            remaining = c - k
            m = lower(h + 1 + eta(remaining))
            if 2 * m > 5 * h - 2 or h < 1 + 2 * eta(remaining):
                continue
            if 2 * remaining >= 2 * h + 1 + 2 * eta(m):
                yield i, j, k


def weak(j):
    return max(0, (j - 1) // 4)


def clique_rows():
    for d in range(2, 20):
        m = max(d, (4 * d - 2) // 3)
        for h in range(d - 1):
            if d < h + 2 + weak(h + weak(m) + 1):
                continue
            for a in range(m, 5 * h - m + 1):
                for b in range(a, 5 * h - a + 1):
                    for k in range(h + 1):
                        slack = h - 2 - weak(a - k) - weak(b - h + k)
                        if slack < 0:
                            continue
                        if not slack:
                            if 3 * k + weak(a) - weak(a - k) > b - h + k:
                                continue
                            if 3 * (h - k) + weak(b) - weak(b - h + k) > a - k:
                                continue
                        yield d, h, a, b, k, slack


def induced_bounds(clique=False):
    """Evaluate both matching estimates, including the weaker clique rounding."""
    minima, small = {}, []
    offset, rounding = (4, weak) if clique else (1, eta)
    rows = clique_rows() if clique else (row for row in first(33) if row[0] >= 20)
    for d, h, a, b, k, slack in rows:
        n = a + b
        excess = rounding(a) + rounding(b)
        for isolates in range((3 * n - 8 * d + 2 * offset) // 5 + 1):
            c_min = h + 1 + (excess + 1) // 2
            for c in range(c_min, 4 * (d - h - 2) + offset + 1):
                loss = d - 2 - h - rounding(c)
                budget = min((5 * h - n - isolates - 8 + 2 * offset) // 4,
                             h - 2 - rounding(max(a - k, c - loss))
                             - rounding(max(b - h + k, c - loss)))
                if budget < 0:
                    continue
                size = 2 * h + 2 + excess - c - isolates - budget
                twice = (5 * h + 4 + 3 * excess + 2 * d - 2 * n
                         - 5 * budget - 4 * isolates - loss)
                bound = max(size, (twice + 1) // 2)
                if clique and not slack:
                    bound = max(bound, 3 * h + excess - weak(a - k)
                                - weak(b - h + k) + isolates - c)
                if clique and bound < 6:
                    small.append((d, h, a, b, k, c))
                minima[d] = min(bound, minima.get(d, bound))
    if clique:
        return small
    return [minima[d] for d in range(20, 34)]


def run():
    for c, s, expected_blocks in [(13, 4, []), (16, 5, [(1, 1, 3)]),
                                  (17, 5, [(1, 1, 4)])]:
        if list(earlier_blocks(c, s)) != expected_blocks:
            raise AssertionError((c, s))
    initial = [row for row in first(19) if row[0] == 19]
    print("Initial cuts", initial)
    sizes = [(25, 25), (26, 26), (26, 27), (27, 27)]
    expected = [(19, 12, a, b, 6, 0) for a, b in sizes]
    expected += [(19, 12, 25, 25, k, 1) for k in (0, 4, 8, 12)]
    if initial != sorted(expected):
        raise AssertionError(initial)

    total = 0
    exceptions = set()
    for a, b in sizes:
        for p, u, v, z in shapes(a, b):
            total += 1
            key = a, b, p, u, v, z
            cases = list(blocks(*key))
            print(key, cases)
            if max(u, v) > 1 or not cases:
                raise AssertionError(key)
            for A, B, left, right in ((a, b, u, v), (b, a, v, u)):
                if p - 1 + left >= fan(B, 6):
                    exceptions.add((A, B, p, left, right, z))
            for i, j, k, l, w in cases:
                if i != j or i not in (1, 2):
                    raise AssertionError(key)
                if u + v + z:
                    # Every block needs an unpaired vertex. There are
                    # at least three disjoint blocks and at most two such vertices.
                    valid = l >= 1 and u + v + z <= 2
                elif a == 25:
                    valid = p == fan(a, 6) == 19 and k == 3 * i
                elif p == 20:
                    # Any two singleton heavy sets together see >=7 pairs.
                    valid = fan(b, 2) >= 7 and 2 * k >= 7 * i - (i == 1)
                else:
                    valid = p == 21 and k >= 4 * i
                if not valid:
                    raise AssertionError((key, i, j, k, l))
    if total != 10:
        raise AssertionError(total)
    if exceptions != {(27, 27, 21, 0, 0, 0), (27, 27, 20, 1, 0, 0)}:
        raise AssertionError(exceptions)
    for key in sorted(exceptions):
        cases = list(blocks(*key, exception=1))
        print("Exceptional pair", key, cases)
        for i, j, k, l, w in cases:
            if i != j or i not in (1, 2) or not l + w:
                raise AssertionError((key, i, j, k, l, w))
    print("All ten shapes and both exceptional cases excluded.")
    values = induced_bounds()
    print("Induced matching estimates for d=20,...,33", values)
    if values != [19, 20, 19, 20, 21, 20, 21, 21, 22, 23, 23, 23, 24, 25]:
        raise AssertionError(values)
    small = induced_bounds(clique=True)
    print("Clique deletion, bound below six", small)
    if small != [(4, 2, 4, 4, 1, 3), (4, 2, 4, 4, 1, 4), (4, 2, 5, 5, 1, 4)]:
        raise AssertionError(small)


if __name__ == "__main__":
    run()
