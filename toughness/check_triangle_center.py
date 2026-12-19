"""Evaluate the two cut bounds for the common-neighborhood triangle family."""

from itertools import combinations_with_replacement
from collections import Counter


def bound(profile):
    f = Counter(profile)
    s, e, t, c, ell, i = (f[key] for key in "SETCLI")
    if ell + i == 0:
        raise ValueError("at least one segment must be restricted")
    a = len(profile)
    extra = int(ell > 0 and ell + i >= 2)
    x = 4 * e + 8 * t + 12 * c
    y = 9 * s + 8 * e + 9 * t + 4 * c + 4 * (ell + extra)
    return 13 * a + 15 + x + 13 * max(ell + 2 * i, 6 - a + (y + 3) // 4)


def reciprocal_bound(p):
    f = Counter(p)
    s, e, t, c, ell, i = (f[key] for key in "SETCLI")
    b = ell - int(i == 0)
    successors = (9*s + 8*e + 9*t + 3)//4 + c + ell + b
    return 93 + 4*e + 8*t + 12*c + max(
        13*(ell + 2*i), 13*successors - 9*(b//2)
    )


def verify():
    print("a  profiles  min(4h bound)  order  minimizing profiles")
    for a in range(6, 13):
        rows = [(bound(p), "".join(p))
                for p in combinations_with_replacement("SETCLI", a)
                if "L" in p or "I" in p]
        minimum = min(rows)[0]
        minimizers = [p for value, p in rows if value == minimum]
        print(a, len(rows), minimum, 9 + (minimum + 3) // 4, *minimizers)
        assert minimum > 180

    boundary = [("".join(p), reciprocal_bound(p))
                for p in combinations_with_replacement("SETCLI", 6)
                if ("L" in p or "I" in p) and reciprocal_bound(p) <= 184]
    assert dict(boundary) == {"SSCIII": 183, "EEEIII": 183,
                              "SSSIII": 184, "SSLIII": 184}
    print("Profiles to exclude at order 55", boundary)
    print("Complete contacts by number of restricted segments")
    minima = []
    profiles = set()
    for k in range(1, 7):
        values = []
        for p in combinations_with_replacement("TUVLI", 6):
            if p.count("L") + p.count("I") != k:
                continue
            # U denotes a full segment of order four, V one of order >= 5.
            coarse = "".join(p).replace("U", "C").replace("V", "C")
            base = reciprocal_bound(coarse)
            ell = p.count("L")
            reciprocal = ell - int("I" not in p)
            ends = 13 * (ell + 2 * p.count("I"))
            extra = 13 * p.count("U")
            x = 8*p.count("T") + 12*(6-k-p.count("T"))
            r = (9*p.count("T")+3)//4 + coarse.count("C") + ell + reciprocal
            successor = 13*r - 9*(reciprocal//2)
            assert base == 93 + x + max(ends, successor)
            values.append(93 + x + 4*p.count("V") + max(ends, successor + extra))
            if values[-1] <= 200:
                profiles.add("".join(p))
        minima.append(min(values))
    assert min(minima) > 196
    print(*minima)
    assert profiles == {"LLLLII", "VLLLII", "ULLLII", "TTLIII"}
    print("Profiles to exclude at order 59", sorted(profiles))
    failures = Counter()
    for j, k, last in combinations_with_replacement(range(3, 30), 3):
        first = 38 - j - k - last
        if first < 3:
            continue
        paths = [(first, 2), (j, 3), (k, 3), (last, 3)]
        orders = {3, first, j, k, last}
        for r in sorted(orders):
            cost = 0
            components = 2 + int(r < max(orders))
            for n, d in paths:
                if n <= r:
                    cost += n - d
                    components += d
                else:
                    cost += min(n - d, max(0, 2*r + 2 - n))
            if 9*(components - 1) > 4*cost:
                failures[r] += 1
                break
        else:
            raise AssertionError(paths)
    assert failures == {3: 660, 4: 16, 5: 24, 6: 9, 7: 1}
    print("First failing order", sorted(failures.items()))


if __name__ == "__main__":
    verify()
