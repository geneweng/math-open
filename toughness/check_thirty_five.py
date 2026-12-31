"""Cut inequalities for thirty_five.tex. Run python3 toughness/check_thirty_five.py."""

from collections import Counter
from itertools import product

from check_sixty import attachments, has_cover
from check_thirty_two import oriented
from check_twenty_three import eta, fan, lower


def two_rows(d, q=35):
    """Keep local data only, with no bound on the full color sizes or sharing."""
    for row in sorted(set(oriented(d, 2))):
        h, a, b, k, c, x, y, u, v, r, s = row
        m = h-k
        if d == q and r+s:
            continue
        f, g = fan(x, u, k-r), fan(y, v, m-s)
        for ia, ib in product(range(c-f+1), range(c-g+1)):
            eu = c-ia-3*k+2*r+eta(x)+u
            ev = c-ib-3*m+2*s+eta(y)+v
            if min(ia+ib-2, c-ia-ib, eu-eta(a), ev-eta(b),
                   a-k+r-c+ib, b-m+s-c+ia) < 0:
                continue
            places = attachments(d, a, b, eu, ev)
            if not places:
                continue
            if not r+s and not has_cover((h, k, c, x, y, u, v, c-ia-ib, ia, ib)):
                continue
            for ra, rb in product(range(min(ia, c-ib-g)+1), range(min(ib, c-ia-f)+1)):
                if d == q and ra+rb:
                    continue
                ea, eb = a-k+r-c+rb, b-m+s-c+ra
                if min(ea, eb, eta(x)+u-eta(c+ea), eta(y)+v-eta(c+eb)) < 0:
                    continue
                for i, j, bu, bv in places:
                    # A missing mate forces its sender to be isolated in W.
                    if not (ra <= i <= ea+ra and rb <= j <= eb+rb):
                        continue
                    if bu < s+ra or bv < r+rb:
                        continue
                    yield row, (ia, ib, eu, ev), (ra, rb, ea, eb), (i, j, bu, bv)


def standard(a, b, eu, ev, i, j, bu, bv):
    """Proposition 4 of sixty.tex."""
    return (i+j <= 2 and max(bu, bv) <= 4 and
            (not i*j or (bu == 2*i+eta(b+i)-ev and bv == 2*j+eta(a+j)-eu)))


def two(d):
    counts = Counter()
    for row, aux, mates, places in two_rows(d):
        h, a, b, k, c, x, y, u, v, r, s = row
        ia, ib, eu, ev = aux
        ra, rb, ea, eb = mates
        i, j, bu, bv = places
        m = h-k
        small = min(ea+ra-i, eb+rb-j)
        assert small <= 3
        left = all(fan(x, u, n) >= 3*n for n in range(1, k-r+1))
        right = all(fan(y, v, n) >= 3*n for n in range(1, m-s+1))
        assert ((left and (right or ia <= 3 or ib == ea == eb == ra == rb == 0))
                or (right and ib <= 3))
        if d == 32:
            assert not r+s
            if standard(a, b, eu, ev, *places):
                counts["standard"] += 1
            else:
                assert small <= 1 and left and right
                counts["avoid"] += 1
        elif d == 33 and r+s and max(r+rb, s+ra) <= 1:
            # In a failure, at most one omitted vertex of either color.
            assert min(a+1-k-c, b+1-m-c) <= 3
            assert ((not r and left and ia <= 3) or (not s and right and ib <= 3)
                    or (not r and left and ib == 0 and b+1-m == c and a-k == c))
            counts["small"] += 1
        else:
            counts["ordinary"] += 1
    return counts


def larger(d):
    counts = Counter()
    for row in sorted(set(oriented(d, 3))):
        h, a, b, k, c, x, y, u, v, r, s = row
        m = h-k
        if d == 35 and r+s:
            continue
        assert not r+s
        f, g = fan(x, u, k, False), fan(y, v, m, False)
        if f > b-m or g > a-k:
            continue
        if d == 32:
            z = lower(d)
            options = [(eu, ev, places)
                       for eu, ev in product(range(eta(a), 2*b-z-d+1),
                                             range(eta(b), 2*a-z-d+1))
                       for places in attachments(d, a, b, eu, ev)]
            if not options:
                continue
            assert all(standard(a, b, eu, ev, *p) for eu, ev, p in options)
        assert min(a-k-g, b-m-f) <= 3
        if not u:
            assert all(fan(x, u, n, False) >= 3*n for n in range(1, k+1))
        if not u+v:
            assert all(fan(y, v, n, False) >= 3*n for n in range(1, m+1))
            counts["triples"] += 1
        elif not u and c-f <= 1:
            counts["pairs"] += 1
        elif not u and c-f <= 3 and all(fan(y, v, n, False) >= 2*n+1 for n in range(1, m+1)):
            counts["omit"] += 1
        else:
            assert a-k == c == g == 37 and v == 1 and d-h-3-eta(c) <= 1
            if u:
                assert u == 1 and x == 37
                assert all(eta(x+n) >= eta(x)+1 for n in range(1, k+1))
            counts["stars"] += 1
    return counts


def sizes(d, a, b, eu, ev, r, s):
    """Full color sizes after the reduction for q=36, t=61."""
    for e, f in ((12, 13), (13, 12)):
        if eu > e or ev > f:
            continue
        for na, nb in product(range(max(a+r, 48), 4*e+2), range(max(b+s, 48), 4*f+2)):
            if (a == na and eu != e) or (b == nb and ev != f):
                continue
            if not r+s and ((a < na and eu == e) or (b < nb and ev == f)):
                continue
            if ((a, b) == (na, nb)) == (d == 36):
                yield na, nb, e, f


def pairs(i, j):
    """Only the first color needs pairs. Use the block argument at four."""
    return i <= 3 or (i == 4 and j == 0)


def two_61(d):
    counts = Counter()
    for row, aux, mates, places in two_rows(d, 36):
        h, a, b, k, c, x, y, u, v, r, s = row
        m = h-k
        ia, ib, eu, ev = aux
        ra, rb, ea, eb = mates
        i, j, bu, bv = places
        left = not r and all(fan(x, u, n) >= 3*n for n in range(1, k+1))
        right = not s and all(fan(y, v, n) >= 3*n for n in range(1, m+1))
        for na, nb, e, f in sizes(d, a, b, eu, ev, r, s):
            if min(na-k-c, nb-m-c, na-a-r-rb, nb-b-s-ra,
                   e-c+ia+3*k-eta(na-k), f-c+ib+3*m-eta(nb-m)) < 0:
                continue
            if min(na-k-c, nb-m-c) <= 3 and (
                    (left and (right or pairs(ia, ib))) or (right and pairs(ib, ia))):
                counts["full"] += 1
                continue
            assert not r+s and left and (right or ia == 0)
            wa, wb = ea+ra-i, eb+rb-j
            assert min(wa, wb) <= 1
            if d == 34:
                counts["gap two"] += 1
            elif d == 33:
                counts["gap three"] += 1
            elif wa == wb == 0:
                assert d == 32
                counts["isolated"] += 1
            else:
                assert d == 32
                if not standard(a, b, eu, ev, *places):
                    assert (i, j, bu, bv, ra, rb, eb, na-k-c) == (0, 1, 0, 6, 0, 0, 2, 4)
                    assert right
                counts["four"] += 1
    return counts


def larger_61(d):
    counts = Counter()
    for row in sorted(set(oriented(d, 3))):
        h, a, b, k, c, x, y, u, v, r, s = row
        m = h-k
        f, g = fan(x, u, k-r, False), fan(y, v, m-s, False)
        if f > b-m+s or g > a-k+r:
            continue
        options = [p for eu, ev in product(range(eta(a), 14), range(eta(b), 14))
                   if any(sizes(d, a, b, eu, ev, r, s))
                   for p in attachments(d, a, b, eu, ev) if p[2] >= s and p[3] >= r]
        if not options:
            continue
        assert min(a-k+r-g, b-m+s-f) <= 3
        if not u:
            assert all(fan(x, u, n, False) >= 3*n for n in range(1, k-r+1))
        if not u+v:
            assert all(fan(y, v, n, False) >= 3*n for n in range(1, m-s+1))
            counts["triples"] += 1
        elif not u and c-f <= 1:
            counts["pairs"] += 1
        elif not u and c-f <= 3 and all(fan(y, v, n, False) >= 2*n+1 for n in range(1, m-s+1)):
            counts["omit"] += 1
        else:
            assert not r+s and c == g == 37 and v == 1 and d-h-3-eta(c) <= 1
            assert a-k == 37 or (a-k == 38 and c-f <= 2)
            if u:
                assert u == 1 and x == a-k == 37
            counts["stars"] += 1
        if d == 32:
            assert not r+s+u and all(bu == 0 and b-m-j == f for i, j, bu, bv in options)
        if d == 33:
            assert not r+s+u+v and min(a-k-g, b-m-f) <= 1
        if d == 34:
            assert not r+s
    return counts


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for d in range(32, 36):
        print(d, dict(two(d)), dict(larger(d)))
    for d in range(32, 37):
        print("61 terminals", d, dict(two_61(d)), dict(larger_61(d)))
