"""Numerical implications of the cut estimates in fifty_nine.tex.

Run python3 toughness/check_fifty_nine.py with assertions enabled.
"""

from collections import Counter
from itertools import product

from check_thirty_two import oriented
from check_twenty_three import eta, fan, lower


def sizes(d):
    """Use the independent sets obtained by adjoining all isolates."""
    choices = list(range(lower(d), 46)) + list(range(47, 50))
    for a, b in product(choices, repeat=2):
        if (min(a, b) >= 47) != (d == 35):
            continue
        for i, j in product(range(a-lower(d)+1), range(b-lower(d)+1)):
            left = 2*a - b + j - d - 2*i - eta(b+i)
            right = 2*b - a + i - d - 2*j - eta(a+j)
            if min(left, right) >= 0:
                yield a, b, i, j


def initial(d):
    """Check the excesses of both sides when the least cut omits a heavy."""
    for h, a, b, k, c, x, y, u, v, r, s in set(oriented(d, 2)):
        if not r+s or max(a, b) > 49:
            continue
        m = h-k
        for ia, ib in product(range(c-fan(x, u, k-r)+1), range(c-fan(y, v, m-s)+1)):
            eu = c-ia-3*k+2*r+eta(x)+u
            ev = c-ib-3*m+2*s+eta(y)+v
            if min(ia+ib-2, c-ia-ib, eu-eta(a), ev-eta(b), 12-eu, 12-ev,
                   a-k+r-c+ib, b-m+s-c+ia) < 0:
                continue
            if min(eu, ev) == 11:
                assert (d, a, b, h, k, c) == (32, 43, 43, 20, 10, 33)
                # All external receivers are joint terminals, yet a missing heavy sees S
                # and S is inside this ordinary set.
                assert a+b-d == d+eu+ev and lower(d) == 43


def two(d, valid):
    counts = Counter()
    for h, a, b, k, c, x, y, u, v, r, s in sorted(set(oriented(d, 2))):
        if (a, b) not in valid or r+s:
            continue
        m = h - k
        ia = c - 3*k + 2*r + eta(x) + u - eta(a)
        ib = c - 3*m + 2*s + eta(y) + v - eta(b)
        if min(ia, ib, ia+ib-2, c-ia-ib) < 0:
            continue
        if fan(x, u, k-r) > c-ia or fan(y, v, m-s) > c-ib:
            continue
        if c-ia > b-m+s or c-ib > a-k+r:
            continue
        if min(a-k+r+ib, b-m+s+ia) < c:
            continue
        if not any(
            (not ra or b < 46) and (not rb or a < 46)
            and min(a-k+r-c+rb, b-m+s-c+ra) >= 0
            and eta(a-k+r+rb) <= eta(x)+u and eta(b-m+s+ra) <= eta(y)+v
            and (aa, bb) == (a, b)
            and i <= a-k+r-c+ra+rb and j <= b-m+s-c+ra+rb
            for ra, rb in product(range(ia+1), range(ib+1))
            for aa, bb, i, j in sizes(d)
        ):
            continue
        assert r == s == 0
        assert all(fan(x, u, j) >= 3*j for j in range(1, k+1))
        if any(fan(y, v, j) < 3*j for j in range(1, m+1)):
            assert ia <= 2
        if d == 32 and max(a, b) >= 47:
            assert a < 46 and b >= 47
            if b-m-c > 2:
                assert (k, m, c, ia, ib, b) in (
                    (10, 10, 34, 2, 1, 47), (10, 11, 35, 3, 0, 49))
        if min(a-k-c+ib, b-m-c+ia) <= 3:
            counts["size"] += 1
        elif min(a, b) >= 47 and min(a-k-c, b-m-c) <= 2:
            counts["leaf"] += 1
        else:
            assert (d, a, b, k, m, c, ia, ib) == (35, 47, 47, 10, 10, 34, 1, 1)
            counts["three"] += 1
    return counts


def larger(d, valid):
    counts = Counter()
    for h, a, b, k, c, x, y, u, v, r, s in sorted(set(oriented(d, 3))):
        if (a, b) not in valid or (a > 45 and r) or (b > 45 and s):
            continue
        assert r == s == 0
        m = h-k
        if d < 35 and u+v:
            # If S escapes W, both actual allowances vanish.
            assert u+v == 1
            assert (a, b) in ((43, 43), (45, 45))
            assert max(fan(x, 0, k, False)-b+m, fan(y, 0, m, False)-a+k) > 0 or (
                fan(x, 0, k, False) == fan(y, 0, m, False) == c)
        f, g = fan(x, u, k, False), fan(y, v, m, False)
        if max(f-b+m, g-a+k) > 0:
            continue
        assert d != 32 or max(a, b) <= 45
        assert min(a-k-g, b-m-f) <= 3
        if not (u or v):
            counts["triples"] += 1
        elif not u and c-f <= 1:
            counts["pairs"] += 1
        elif not u and c-f <= 2:
            assert all(fan(y, v, j, False) >= 2*j+1 for j in range(1, m+1))
            counts["omit"] += 1
        elif not u:
            assert v == 1 and a-k == g == c
            assert d-h-3-eta(c) <= 1
            assert all(fan(y, v, j, False) >= 2*j for j in range(1, m+1))
            counts["collision"] += 1
        else:
            assert x == y == c == a-k == g == 37 and u == v == 1
            assert d-h-3-eta(c) == 0
            assert all(fan(x, u, j, False) >= 3*j-1 for j in range(1, k+1))
            assert all(fan(y, v, j, False) >= 2*j+1 for j in range(1, m+1))
            counts["both"] += 1
    return counts


def cycle_patterns():
    """Test the numerical reductions of Lemma 2 before its last cut."""
    remaining = []
    for k in range(2, 7):
        for s, p in product(range(k+1), repeat=2):
            if s+p < 2 or 2*s+3*p > 2*k:
                continue
            for a in range(k-s, k+1):
                b = 2*k-s-a
                if s == k and min(a, b):  # alternating singleton classes and loops
                    continue
                if eta(a)+eta(b) > 2*p+3*s-2*k:
                    continue
                if p or 3*max(a, b)+eta(max(a, b)) <= 2*k:
                    remaining.append((k, s, p, a, b))
                    assert 2*p+3*s-2*k == eta(a)+eta(b) == 2
                    assert 3*s+4*p+eta(s+p) > 2*k+2*p+2
    assert remaining == [(5, 4, 0, 3, 3)] + [(6, 4, 1, a, 8-a) for a in range(3, 6)]


def attachments():
    """All rows of the attachment table, including the exchanged colors."""
    rows = set()
    for a, b, i, j in sizes(32):
        if max(a, b) > 45:
            continue
        left = 2*a-b+j-43
        right = 2*b-a+i-43
        assert i+j <= 2 and max(left, right) <= 4
        if j >= 2 and right >= 4:
            assert (a, b, i, j) == (43, 45, 0, 2)
        if i and j:
            assert left == 2*i+eta(b+i)-11
            assert right == 2*j+eta(a+j)-11
        if a <= b:
            rows.add((a, b, i, j, left, right))
    assert len(rows) == 9
    return sorted(rows)


def three_loops():
    """Check degrees and acyclicity for both ways to connect the contacts."""
    original = {("p", "z"), ("q", "z"), ("p", "q"),
                ("x", "ta"), ("i", "ta"), ("x", "i"),
                ("y", "tb"), ("j", "tb"), ("y", "j")}
    cuts = {("p", "z"), ("i", "ta"), ("j", "tb")}
    inserted = {("p", "ta"), ("i", "u"), ("j", "v")}
    for outside in [{("u", "v")}, {("u", "l"), ("v", "r")}]:
        edges = (original - cuts) | inserted | outside
        deg = Counter()
        components = {}
        for a, b in edges:
            deg.update([a, b])
            first = components.get(a, {a})
            second = components.get(b, {b})
            assert first.isdisjoint(second)
            joined = first | second
            for z in joined:
                components[z] = joined
        assert all(deg[z] == 2 for z in "pqxyijuv")
        assert max(deg.values()) == 2
        assert (deg["z"], deg["ta"], deg["tb"]) == (1, 2, 1)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run without -O")
    cycle_patterns()
    for d in range(32, 36):
        initial(d)
        pairs = {(a, b) for a, b, i, j in sizes(d)}
        small, large = two(d, pairs), larger(d, pairs)
        values = tuple(small[c] for c in ("size", "leaf", "three")) + tuple(
            large[c] for c in ("triples", "pairs", "omit", "collision", "both"))
        assert values == {
            32: (33, 0, 0, 2, 1, 0, 0, 0),
            33: (13, 0, 0, 2, 0, 0, 0, 0),
            34: (4, 0, 0, 1, 0, 0, 0, 0),
            35: (35, 3, 1, 10, 12, 3, 3, 3),
        }[d]
        print(d, *values)
    print("Attachment table (a, b, i, j, B_U, B_V)")
    for row in attachments():
        print(*row)
    three_loops()
    print("Three loops: both contact configurations passed.")
