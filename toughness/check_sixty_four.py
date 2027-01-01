"""Necessary local parameter tests for sixty_four.tex. Run with assertions enabled."""

from collections import Counter
from itertools import product
from pathlib import Path

from check_thirty_five import pairs, two_rows
from check_sixty import attachments
from check_thirty_two import oriented
from check_twenty_three import eta, fan, lower

Q = 37


def five(row, aux, mates, places):
    """Apply the five-repetition argument up to exchanging the colors."""
    h, a, b, k, c, x, y, u, v, r, s = row
    ia, ib, eu, ev = aux
    ra, rb, ea, eb = mates
    i, j, bu, bv = places
    assert not r+s+u+v
    if bu > bv or (bu == bv and i-ra < j-rb):
        i, j, bu, bv, ra, rb, ea, eb = j, i, bv, bu, rb, ra, eb, ea
        a, b, ia, ib, eu, ev = b, a, ib, ia, ev, eu
    wa, wb = ea+ra-i, eb+rb-j
    su = bu-max(0, 2*i+eta(b+i)-ev)
    sv = bv-max(0, 2*j+eta(a+j)-eu)
    assert min(su, sv) >= 0 and (min(wa, wb) <= 1 or wa == wb == 2)
    if (i > ra and bu < 2) or (j > rb and bv < 2):
        return "capacity"
    assert bu <= 3 and bv <= 6 and (bv < 6 or j > rb)
    if max(i-ra, j-rb) >= 2:
        assert j-rb == 2 and bu <= 2 and su == 0 and (bu == 0 or sv == 0)
        return "mixed"
    if bu == 3:
        assert i-ra == 1 and bv <= 4
    if bu == bv == 2 and not i+j and wa == wb == 2 and ia == ib == 1:
        return "square"
    if min(su, sv) >= 2:
        assert (bu, bv, i, j, ra, rb) == (2, 3, 0, 1, 0, 1) or (
            bu, bv, i, j, ra, rb) == (2, 2, 0, 1, 0, 1)
        assert wa == wb == 1
        return "cycles"
    if bu and bv >= 4 and sv >= 2:
        if rb:
            assert bv == 4
            return "mate"
        assert not ra
        if bu == 1:
            assert j == 1 and not i+ib and wa <= 1
            return "one"
        assert bu in (2, 3) and bv == 4 and i == 1 and j == 0
        assert max(wa, wb) <= 1
        return "entries"
    return "ordinary"


def two(d, profiles):
    counts = Counter()
    for row, aux, mates, places in two_rows(d, Q):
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
        if full and d-h-2 == eta(c):
            counts["exact"] += 1
        elif full and wa == wb == 0 and not (ra*ea+rb*eb):
            counts["owners"] += 1
        elif strong and not i+j and max(ea, eb) <= 1:
            counts["simultaneous"] += 1
        elif local and min(wa, wb) <= 3 and Q-d <= 2:
            if Q-d == 2:
                assert not r+s or max(r+rb, s+ra) > 1 or (
                    full and min(a+1-k-c, b+1-m-c) <= 3)
            counts["small"] += 1
        elif Q-d == 3:
            assert local and min(wa, wb) <= 2
            if r+s:
                assert (a,b,k,m,c,r,s,ia,ib,ra,rb,eu,ev) == (
                    47,48,11,11,36,1,0,2,0,0,0,12,12)
                assert u == v == 0
            counts["three"] += 1
        elif Q-d == 4:
            assert not r+s and min(wa, wb) <= 2 and i+j-ra-rb <= 3
            assert left and (right or ia <= 3)
            counts["four"] += 1
        elif Q-d == 5:
            assert left and right
            profiles[five(row, aux, mates, places)] += 1
            counts["five"] += 1
        else:
            assert d >= 36 and not r+s+ra+rb
            if ia == 5:
                assert left and a-k == c and ib == ea == 0
            else:
                assert a == b == 51 and k == m == 12 and c == x == y == 39
                assert ia == ib == u == v == 1 and ea == eb == 0
                assert all(fan(x, u, n) >= 3*n-1 for n in range(1, k+1))
            counts["exception"] += 1
    return counts


def larger(d):
    counts = Counter()
    for row in sorted(set(oriented(d, 3))):
        h, a, b, k, c, x, y, u, v, r, s = row
        m = h-k
        f, g = fan(x, u, k-r, False), fan(y, v, m-s, False)
        if f > b-m+s or g > a-k+r or (Q == d and r+s):
            continue
        z = lower(d)
        options = [p for eu, ev in product(range(eta(a), 2*b-z-d+1),
                                           range(eta(b), 2*a-z-d+1))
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
        elif c == g == 37:
            assert not r+s and v == 1 and d-h-3-eta(c) <= 1
            assert a-k == 37 or (a-k == 38 and c-f <= 2)
            if u:
                assert u == 1 and x == a-k == 37
            counts["stars"] += 1
        else:
            assert Q == d and not r+s+u and v == 1
            assert d-h-3-eta(c) == 0 and 40 == g <= a-k <= 41
            counts["extra"] += 1
        if d == 32:
            assert not r+s+u and all(bu == 0 and b-m-j == f for i,j,bu,bv in options)
        elif d == 33:
            assert not r+s+u+v and min(a-k-g,b-m-f) <= 1
            for i, j, bu, bv in options:
                assert min(i, a-k-g)+min(j, b-m-f) <= 3
        elif d == 34:
            assert not r+s and min(a-k-g, b-m-f) <= 2
        elif d == 35 and r+s and max(r,s) <= 1:
            assert not r+u and c-f <= 1 and min(a+1-k-g, b+1-m-f) <= 3
    return counts


def verify(results, profiles):
    """Check both tables and the subdivision of the five-repetition cases against the text."""
    tex = Path(__file__).with_name("sixty_four.tex").read_text(encoding="utf-8")
    columns = ["exact owners simultaneous small three four five exception".split(),
               "triples pairs omit stars extra".split()]
    tables = tex.split(r"\begin{tabular}")[1:]
    assert len(tables) == len(columns)
    for index, (table, names) in enumerate(zip(tables, columns)):
        rows = [tuple(map(int, line.removesuffix("\\\\").split("&")))
                for line in table.split(r"\end{tabular}")[0].splitlines()
                if line[:1].isdigit()]
        expected = []
        for d, counts in results.items():
            assert not set(counts[index]).difference(names)
            expected.append((d, *(counts[index][name] for name in names)))
        assert rows == expected, (rows, expected)
        print("Table", index+1, "verified,", sum(sum(row[1:]) for row in rows), "tuples")
    total = sum(profiles.values())
    assert total == results[32][0]["five"]
    order = "capacity mixed square cycles mate one entries ordinary".split()
    assert set(profiles) == set(order)
    assert ",".join(str(profiles[name]) for name in order) in tex


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    profiles = Counter()
    results = {d: (two(d, profiles), larger(d)) for d in range(32, 38)}
    for d, values in results.items():
        print(d, *map(dict, values))
    print(profiles)
    verify(results, profiles)
