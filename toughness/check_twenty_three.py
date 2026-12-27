"""Integer checks for twenty_three.tex, using only the Python standard library.

Run python3 toughness/check_twenty_three.py from the repository root.
The cases are necessary parameter inequalities, not an enumeration of graphs.
"""

from collections import defaultdict
from itertools import product


def eta(n):
    return (n + 2) // 4


def lower(d):
    return (4 * d + 1) // 3


def fan(base, slack, j, two=True):
    """Neighborhood bound for j heavy vertices of one ordinary color."""
    if not j:
        return 0
    if two:
        return max(2 * j + 1, 3 * j + eta(base + j) - eta(base) - slack)
    if base + j < slack:
        return 3
    return max(3, 3 * j - 2 * slack + eta(base + j - slack) - eta(base))


def cuts(d, delta):
    """Test deficit two exactly, or relax a larger deficit to three."""
    two = delta == 2
    m = lower(d)
    for h in range(delta, d - delta + 1):
        upper = 5 * h - 4 * delta + 2
        for a in range(m, upper - m + 1):
            for b in range(a, upper - a + 1):
                first = h + (eta(a) + eta(b) + delta + 1) // 2
                for c in range(first, 4 * (d - delta - h) + 2):
                    lost = 0 if two else d - h - delta - eta(c)
                    for k in range(h + 1):
                        x, y = max(a - k, c - lost), max(b - h + k, c - lost)
                        budget = h - delta - eta(x) - eta(y)
                        for r in range(min(k, budget // 2) + 1):
                            for s in range(min(h - k, budget // 2 - r) + 1):
                                available = budget - 2 * (r + s)
                                for u in range(available + 1):
                                    v = available - u
                                    f = fan(x, u, k - r, two)
                                    g = fan(y, v, h - k - s, two)
                                    if max(f, g) > c:
                                        continue
                                    if two and (f > a - k + r or g > b - h + k + s):
                                        continue
                                    if not budget and (f > b - h + k or g > a - k):
                                        continue
                                    yield h, a, b, k, c, x, y, u, v, r, s


def profiles(rows):
    """Retain the cut parameters needed at block complements."""
    for h, a, b, k, c, x, y, u, v, r, s in rows:
        if r or s:
            raise AssertionError("heavy vertex outside W")
        if k > h - k:
            k, x, y, u, v = h - k, y, x, v, u
        f, g = fan(x, u, k), fan(y, v, h - k)
        for ra, rb in product(range(c - f + 1), range(c - g + 1)):
            p = c - ra - rb
            if 2 * p + ra + rb >= 2 * h + 2 + eta(a) + eta(b):
                yield h, k, c, x, y, u, v, p, ra, rb


def blocks(profile):
    h, k, c, x, y, u, v, p, ra, rb = profile
    for i, j in product(range(k + 1), range(h - k + 1)):
        if not i + j:
            continue
        remaining = h - i - j
        for la, lb in product(range(ra + 1), range(rb + 1)):
            if not la + lb:
                continue
            lo = max(0, fan(x, u, i) - lb, fan(y, v, j) - la)
            hi = p - max(0, fan(x, u, k - i) - rb + lb,
                         fan(y, v, h - k - j) - ra + la)
            for z in range(lo, hi + 1):
                components = c - z - la - lb
                m = lower(remaining + 1 + eta(components))
                if 2 * m > 5 * remaining - 2:
                    continue
                if remaining < 1 + 2 * eta(components):
                    continue
                vertices = 2 * (p - z) + ra + rb - la - lb
                if vertices >= 2 * remaining + 1 + 2 * eta(m):
                    yield i, j, z, la, lb


def covers(profile, options):
    """Reachable sums. Unused pairs and isolates are allowed."""
    h, k, _, _, _, _, _, p, ra, rb = profile
    limits = (k, h - k, p, ra, rb)
    pending = [((0, 0, 0, 0, 0), 0)]
    seen = set(pending)
    while pending:
        total, depth = pending.pop()
        if total[:2] == limits[:2]:
            yield depth, sum(limits[2:]) - sum(total[2:])
            continue
        for option in options:
            nxt = tuple(a + b for a, b in zip(total, option))
            state = (nxt, depth + 1)
            if state not in seen and all(a <= b for a, b in zip(nxt, limits)):
                pending.append(state)
                seen.add(state)


def remaining(row, full):
    h, a, b, k, c, x, y, u, v, r, s = row
    if r or s:
        raise AssertionError("heavy vertex outside W")
    # In the full ordinary cut W=D, the c light pairs
    # require c vertices per color and at least one other light vertex.
    na, nb = a - k, b - h + k
    if not full:
        return True
    return min(na, nb) >= c and na + nb > 2 * c


def main():
    print("d   M>=3  M=2  retained  profiles  block rows  covers")
    table = defaultdict(set)
    for d in range(23, 30):
        larger = list(cuts(d, 3))
        expected = [] if d != 28 else [
            (17, 37, 37, 8, 29, 29, 28, 0, 0, 0, 0),
            (17, 37, 37, 9, 29, 28, 29, 0, 0, 0, 0),
        ]
        if larger != expected:
            raise AssertionError(larger)
        rows = list(cuts(d, 2))
        retained = [row for row in rows if remaining(row, full=(d >= 28))]
        cases = set(profiles(retained))
        count = 0
        surviving = set()
        for case in sorted(cases):
            options = list(blocks(case))
            count += len(options)
            for size, unused in covers(case, options):
                if d != 29 or (size, unused) != (2, 0):
                    raise AssertionError((case, size, unused))
                surviving.add(case)
            if d == 23:
                table[case[0], case[2]].update(
                    (i, j, z + la + lb) for i, j, z, la, lb in options)
        successes = len(surviving)
        print(f"{d} {len(larger):5} {len(rows):4} {len(retained):9} "
              f"{len(cases):9} {count:11} {successes:7}")
        if d == 29:
            extra = set()
            for row in retained:
                if surviving.intersection(profiles([row])):
                    h, a, b, k, c = row[:5]
                    extra.add(tuple(sorted((a - k - c, b - h + k - c))))
            print("d=29, W=D: two blocks, no unused components, extras", sorted(extra))
            if extra != {(0, 1), (0, 2)} or successes != 13:
                raise AssertionError(extra)
    print("d=23: (h,c) -> (i,j,n)")
    for key in sorted(table):
        print(key, sorted(table[key]))


if __name__ == "__main__":
    main()
