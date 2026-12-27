"""Integer bounds in the proof of the endpoint theorem, no graph data needed.

Run with python3 toughness/check_sixteen.py. The tests enumerate necessary
conditions only. The structural steps, including the final contradiction,
are proved in the paper.
"""

from itertools import product


def eta(n):
    return (n + 2) // 4


def lower(d):
    # Least m with m >= d + eta(m).
    return (4 * d + 1) // 3


def first(limit):
    for d in range(2, limit + 1):
        m = lower(d)
        for h in range(d - 1):
            c_min = h + eta(m) + 1
            if d < h + 2 + eta(c_min):
                continue
            cap = 5 * h - 6
            for a in range(m, cap - m + 1):
                for b in range(a, cap - a + 1):
                    for i in range(h + 1):
                        # i heavy receivers in A, h-i in B. The two
                        # ordinary sizes are a,b, in increasing order.
                        slack = h - 2 - eta(a - i) - eta(b - h + i)
                        if slack < 0:
                            continue
                        if slack > 0:
                            yield (d, h, a, b, i, slack)
                            continue
                        need_a = 3 * (h - i) + eta(b) - eta(b - h + i)
                        need_b = 3 * i + eta(a) - eta(a - i)
                        if need_a <= a - i and need_b <= b - h + i:
                            yield (d, h, a, b, i, slack)


def second(c, s):
    # c pairs, s heavy vertices of each color.
    n = c + s
    total = 2 * c + eta(c) - 2 * s
    excess = total - n

    def fan(j):
        return 3 * j + eta(c + j) - eta(c)

    def damage(p, r):
        # Remove p ordinary senders including r heavy vertices.
        ends = min(p - r, c - fan(s - r))
        hubs = max(k for k in range(s + 1) if fan(k) <= p - r)
        return ends + hubs

    for i, j in product(range(s + 1), repeat=2):
        # i heavy receivers in B and j in A cease to be heavy.
        h = 2 * s - i - j
        for x, y in product(range(max(1, fan(i)), c + 1),
                            range(max(1, fan(j)), c + 1)):
            # x,y are the numbers removed from the auxiliary sets.
            components = c - min(x, y)
            m = lower(h + 2 + eta(components))
            f = 2 * c - x - y - 2 * h
            if 2 * m > 5 * h - 2 or f < 1 + 2 * eta(m):
                continue
            missing = total - (2 * c - x - y + eta(components) - h)
            gain = 2 * excess + 1 - f
            for p, q in product(range(n - m + 1), repeat=2):
                if f < 1 + eta(n - p) + eta(n - q):
                    continue
                ca = max(components, n - p - (s - j))
                cb = max(components, n - q - (s - i))
                if eta(ca) + eta(cb) > h - 1:
                    continue
                for r, u in product(range(min(s, p) + 1),
                                    range(min(s, q) + 1)):
                    outside = max(0, r - j) + max(0, u - i)
                    if 2 * n - p - q > 5 * h - 2 - 9 * outside:
                        continue
                    ga, gb = damage(p, r) - 2 * p, damage(q, u) - 2 * q
                    if ga + missing - 1 + excess - eta(n - q) < gain:
                        continue
                    if gb + missing - 1 + excess - eta(n - p) < gain:
                        continue
                    union_loss = p - r + q - u + eta(c) - eta(c - min(p - r, q - u))
                    if ga + gb + union_loss + missing - 1 < gain:
                        continue
                    yield (i, j, x, y, p, q, r, u)


def run():
    rows = list(first(18))
    print('Initial cuts:', rows)
    if rows != [(13, 8, 17, 17, 4, 0), (16, 10, 21, 21, 5, 0),
                (16, 10, 22, 22, 5, 0)]:
        raise AssertionError(rows)
    for _, _, n, _, s, _ in rows:
        c = n - s
        cases = list(second(c, s))
        print('Pairs:', c, 'remaining tuples:', cases)
        r = c - 13
        expected = [] if not r else [
            (1, 1, r + a, r + b, r + 1, r + 1, 1, 1)
            for a, b in [(0, 0), (0, 1), (1, 0)]]
        if cases != expected:
            raise AssertionError(cases)


if __name__ == '__main__':
    run()
