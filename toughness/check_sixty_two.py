"""Necessary integer conditions in sixty_two.tex. Run with python3, assertions on."""

from collections import Counter
from functools import lru_cache
from itertools import product
from pathlib import Path

from check_thirty_five import pairs, sizes as sizes_61, standard, two_rows
from check_sixty import attachments
from check_thirty_two import oriented
from check_twenty_three import eta, fan, lower


@lru_cache(None)
def sizes(q, d, a, b, eu, ev, r, s):
    """At q=36 use a single placeholder and no full-side restrictions."""
    if q == 36:
        return [(None, None, None, None)]
    assert q == 37
    out = []
    for e, f in ((12, 13), (13, 12)):
        if eu > e or ev > f:
            continue
        for na, nb in product(range(max(a+r, lower(q)), 4*e+2),
                              range(max(b+s, lower(q)), 4*f+2)):
            if (a == na and eu != e) or (b == nb and ev != f):
                continue
            if not r+s and ((a < na and eu == e) or (b < nb and ev == f)):
                continue
            if ((a, b) == (na, nb)) == (d == q):
                out.append((na, nb, e, f))
    return out


def five(i, j, bu, bv, ra, rb, a, b, eu, ev):
    """Check the three attachment alternatives up to exchanging colors."""
    assert i+j-ra-rb <= 1
    if bu > bv:
        i, j, bu, bv, ra, rb, a, b, eu, ev = j, i, bv, bu, rb, ra, b, a, ev, eu
    if not bu:
        assert bv in (2, 3, 4, 6) and (bv < 6 or j-rb == 1)
    elif bu == 1:
        assert bv <= 4 and i == 0 and j == 1
        assert bv-(2*j+eta(a+j)-eu) <= 1
        assert (bv == 2 and rb == 1) or (bv == 4 and rb == 0)
    else:
        assert (bu, bv, i, j, ra, rb) == (2, 3, 1, 1, 1, 0)
        assert bu == 2*i+eta(b+i)-ev and bv == 2*j+eta(a+j)-eu


def two(q, d):
    counts = Counter()
    for row, aux, mates, places in two_rows(d, q):
        h, a, b, k, c, x, y, u, v, r, s = row
        m = h-k
        ia, ib, eu, ev = aux
        ra, rb, ea, eb = mates
        i, j, bu, bv = places
        la = all(fan(x, u, n) >= 3*n for n in range(1, k-r+1))
        lb = all(fan(y, v, n) >= 3*n for n in range(1, m-s+1))
        left, right = la and not r, lb and not s
        wa, wb = ea+ra-i, eb+rb-j
        full = (left and (right or pairs(ia, ib))) or (right and pairs(ib, ia))
        local = (la and (lb or pairs(ia, ib))) or (lb and pairs(ib, ia))
        strong = (left and (right or ia == 0)) or (right and ib == 0)
        for na, nb, e, f in sizes(q, d, a, b, eu, ev, r, s):
            if q == 37 and min(na-k-c, nb-m-c, na-a-r-rb, nb-b-s-ra,
                   e-c+ia+3*k-eta(na-k), f-c+ib+3*m-eta(nb-m)) < 0:
                continue
            if q == 37 and full and min(na-k-c, nb-m-c) <= 3:
                counts["full"] += 1
            elif full and d-h-2 == eta(c):
                counts["exact"] += 1
            elif full and wa == wb == 0 and not (ra*ea+rb*eb):
                counts["owners"] += 1
            elif strong and not i+j and max(ea, eb) <= 1:
                counts["simultaneous"] += 1
            elif local and min(wa, wb) <= 3 and q-d <= 2:
                if q-d == 2:
                    if q == 36:
                        assert (not r+s or max(r+rb, s+ra) > 1 or
                                (full and min(a+1-k-c, b+1-m-c) <= 3))
                    else:
                        assert max(na-a, nb-b) > 1 or (eu, ev) != (e, f)
                counts["small"] += 1
            elif q-d == 3:
                assert not r+s and local and min(wa, wb) <= 3
                assert min(wa, wb) <= 1 or wa == wb == 2 or standard(a, b, eu, ev, *places)
                counts["three"] += 1
            elif q-d >= 4:
                assert not r+s and left and right
                assert min(wa, wb) <= 1 or wa == wb == 2
                if q-d == 4:
                    assert max(bu, bv) <= 6
                    assert i+j-ra-rb <= 2 or ((i-ra, j-rb) == (1, 2) and bu <= 2)
                    counts["four"] += 1
                else:
                    assert q-d == 5 and min(wa, wb) <= 1
                    five(i, j, bu, bv, ra, rb, a, b, eu, ev)
                    if max(bu, bv) == 6:
                        assert bu == 0 and na-k-c == 4 and wb <= 1
                    counts["five"] += 1
            else:
                assert q == d == 36
                if c == 41:
                    assert not r+s+ra+rb+ea+ib and a-k == c and left
                    assert ia == 5 and eb == j
                    counts["exception"] += 1
                    continue
                assert a == b == 51 and k == m == 12
                assert c == x == y == 39 and ia == ib == u == v == 1
                assert not r+s+ra+rb+ea+eb
                assert all(fan(x, u, n) >= 3*n-1 for n in range(1, k+1))
                counts["exception"] += 1
    return counts


def larger(q, d):
    counts = Counter()
    for row in sorted(set(oriented(d, 3))):
        h, a, b, k, c, x, y, u, v, r, s = row
        m = h-k
        f, g = fan(x, u, k-r, False), fan(y, v, m-s, False)
        if f > b-m+s or g > a-k+r:
            continue
        if q == d and r+s:
            continue
        z = lower(d)
        options = [(na, nb, p) for eu, ev in product(range(eta(a), 2*b-z-d+1),
                                                     range(eta(b), 2*a-z-d+1))
                   for na, nb, e, ef in sizes(q, d, a, b, eu, ev, r, s)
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
            assert not r+s+u and all(bu == 0 and b-m-j == f for _, _, (i, j, bu, bv) in options)
        elif d == 33:
            assert not r+s+u+v and min(a-k-g, b-m-f) <= 1
            if q == 37:
                assert all(i+j <= 2 and max(bu, bv) <= 6 for _, _, (i, j, bu, bv) in options)
        elif q-d == 3:
            assert not r+s
            for na, nb, _ in options:
                assert (not u+v and min(na-k-g, nb-m-f) <= 3) or min(a-k-g, b-m-f) <= 1
        elif q-d == 2 and r+s:
            assert q == 37 and not r+u and c-f <= 1
            assert all(min(na-k-g, nb-m-f) <= 3 for na, nb, _ in options
                       if max(na-a, nb-b) <= 1)
    return counts


def repair_61():
    """Check the isolated extras column of the preceding paper, including outside mates."""
    total = moved = 0
    for row, aux, mates, places in two_rows(32, 36):
        h, a, b, k, c, x, y, u, v, r, s = row
        m = h-k
        ia, ib, eu, ev = aux
        ra, rb, ea, eb = mates
        i, j, bu, bv = places
        if i != ea+ra or j != eb+rb:
            continue
        left = not r and all(fan(x, u, n) >= 3*n for n in range(1, k+1))
        right = not s and all(fan(y, v, n) >= 3*n for n in range(1, m+1))
        for na, nb, e, f in sizes_61(32, a, b, eu, ev, r, s):
            if min(na-k-c, nb-m-c, na-a-r-rb, nb-b-s-ra,
                   e-c+ia+3*k-eta(na-k), f-c+ib+3*m-eta(nb-m)) < 0:
                continue
            if min(na-k-c, nb-m-c) <= 3 and (
                    (left and (right or pairs(ia, ib))) or (right and pairs(ib, ia))):
                continue
            total += 1
            if ra*ea+rb*eb:
                assert (a, b, k, m, c) == (43, 45, 10, 10, 34)
                assert mates == (0, 1, 0, 1) and places == (0, 2, 0, 3)
                assert left and right and not u+v
                moved += 1
    assert (total, moved) == (295, 8)
    return total, moved


def compare_tables(results):
    """Check all printed numerical entries against the classifications."""
    tex = Path(__file__).with_name("sixty_two.tex").read_text(encoding="utf-8")
    tables = tex.split(r"\begin{tabular}")[1:]
    columns = [
        "full exact owners simultaneous small three four five exception".split(),
        "triples pairs omit stars".split(),
    ]
    assert len(tables) == len(columns)
    for index, (table, names) in enumerate(zip(tables, columns)):
        rows = []
        q = None
        for line in table.split(r"\end{tabular}")[0].splitlines():
            if not line.startswith(("36&", "37&", "&")):
                continue
            values = line.removesuffix("\\\\").split("&")
            if values[0]:
                q = int(values[0])
            rows.append((q, *map(int, values[1:])))
        expected = []
        for (q, d), counts in results.items():
            assert not set(counts[index]).difference(names)
            expected.append((q, d, *(counts[index][name] for name in names)))
        assert rows == expected, (rows, expected)
        print("Table", index+1, "verified,", sum(sum(row[2:]) for row in rows), "tuples")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    print("61 terminals (isolated, reassigned)", repair_61())
    results = {}
    for q in (36, 37):
        for d in range(32, q+1):
            results[q, d] = two(q, d), larger(q, d)
            print(q, d, *map(dict, results[q, d]))
    compare_tables(results)
