"""Necessary parameter tests for sixty_three.tex. Run with assertions enabled."""

from collections import Counter
from functools import lru_cache
from itertools import product
from pathlib import Path

from check_thirty_five import pairs, standard, two_rows
from check_sixty import attachments
from check_thirty_two import oriented
from check_twenty_three import eta, fan, lower

Q = 37


@lru_cache(None)
def sizes(d, a, b, eu, ev, r, s):
    out = []
    for e in range(12, 15):
        f = 26-e
        if eu > e or ev > f:
            continue
        for na, nb in product(range(max(a+r, lower(Q)), 4*e+2),
                              range(max(b+s, lower(Q)), 4*f+2)):
            if (a == na and eu != e) or (b == nb and ev != f):
                continue
            if not r+s and ((a < na and eu == e) or (b < nb and ev == f)):
                continue
            if ((a, b) == (na, nb)) == (d == Q):
                out.append((na, nb, e, f))
    return out


def five(row, aux, mates, places, na, nb):
    """Orient by the place counts. The spare counts bound roots missing I."""
    h, a, b, k, c, x, y, u, v, r, s = row
    m = h-k
    ia, ib, eu, ev = aux
    ra, rb, ea, eb = mates
    i, j, bu, bv = places
    if bu > bv or (bu == bv == 1 and i > j):
        bu, bv, i, j, ra, rb, ea, eb = bv, bu, j, i, rb, ra, eb, ea
        a, b, k, m, ia, ib, eu, ev, na, nb = b, a, m, k, ib, ia, ev, eu, nb, na
    wa, wb = ea+ra-i, eb+rb-j
    su = bu-max(0, 2*i+eta(b+i)-ev)
    sv = bv-max(0, 2*j+eta(a+j)-eu)
    assert min(su, sv) >= 0 and bv <= 6
    assert not r+s+u+v and (min(wa, wb) <= 1 or wa == wb == 2)
    if bv == 6:
        assert j > rb
    if j-rb >= 2 or i-ra >= 2:
        assert j-rb == 2 and bu <= 2 and su == 0 and sv <= 1
        assert not su+sv or bu == 0
        return "mixed"
    assert max(i-ra, j-rb) <= 1
    if not bu:
        return "zero"
    if not su+sv:
        assert bu <= 2
        return "tight"
    if bu == 1:
        assert i == 0
        if bv <= 5:
            assert sv <= 1 and (bv < 5 or rb == 1)
            return "one"
        assert (j, rb, wb) == (1, 0, 0) and na-k-c <= 5
        return "six"
    if bu == 2:
        if bv == 2:
            assert i == j == 0 and wa == wb == 2 and ia == ib == 1
            return "square"
        assert bv == 3 and su == 0 and j == 0
        return "asymmetric"
    assert bu == 3
    if bv == 3:
        assert (i, j, ra, rb, su, sv) == (1, 1, 0, 0, 1, 1)
        return "balanced"
    assert bv == 4 and (i, j, ra, rb, su) == (1, 0, 0, 0, 1)
    assert na-k-c <= 5 and wb <= 1
    return "seven"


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
        for na, nb, e, f in sizes(d, a, b, eu, ev, r, s):
            if min(na-k-c, nb-m-c, na-a-r-rb, nb-b-s-ra,
                   e-c+ia+3*k-eta(na-k), f-c+ib+3*m-eta(nb-m)) < 0:
                continue
            if full and min(na-k-c, nb-m-c) <= 3:
                counts["full"] += 1
            elif full and d-h-2 == eta(c):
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
                assert local and min(wa, wb) <= 3
                if r+s:
                    assert (a,b,k,m,c,r,s,ia,ib,ra,rb,eu,ev) == (
                        47,48,11,11,36,1,0,2,0,0,0,12,12)
                    assert u == v == 0 and e == f == 13
                else:
                    assert min(wa, wb) <= 1 or wa == wb == 2 or standard(a,b,eu,ev,*places)
                counts["three"] += 1
            elif Q-d == 4:
                assert not r+s and (min(wa, wb) <= 1 or wa == wb == 2)
                assert left and (right or ia <= 3)
                if max(bu, bv) > 6:
                    assert right and na == a and nb-b == 4 and not ra+rb+eb+j
                    assert ea == 4 and 1 <= i <= 3 and bu == 9
                else:
                    assert i+j-ra-rb <= 2 or ((i-ra, j-rb) == (1, 2) and bu <= 2)
                counts["four"] += 1
            elif Q-d == 5:
                assert left and right
                profiles[five(row, aux, mates, places, na, nb)] += 1
                counts["five"] += 1
            else:
                assert d == Q and a == b == 51 and k == m == 12
                assert c == x == y == 39 and ia == ib == u == v == 1
                assert not r+s+ra+rb+ea+eb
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
        options = [(na, nb, p) for eu, ev in product(range(eta(a), 2*b-z-d+1),
                                                     range(eta(b), 2*a-z-d+1))
                   for na, nb, e, ef in sizes(d, a, b, eu, ev, r, s)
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
            assert not r+s+u and all(bu == 0 and b-m-j == f for _, _, (i,j,bu,bv) in options)
        elif d == 33:
            assert not r+s+u+v and min(a-k-g,b-m-f) <= 1
            for _, _, (i,j,bu,bv) in options:
                assert max(bu,bv) <= 6
                if i+j > 2:
                    assert a-k-g <= 1 and j <= 3 and a-k-g+j <= 3
        elif d == 34:
            assert not r+s
            for na, nb, _ in options:
                assert (not u+v and min(na-k-g,nb-m-f) <= 3) or min(a-k-g,b-m-f) <= 2
        elif d == 35 and r+s and max(r,s) <= 1:
            assert not r+u and c-f <= 1
            assert all(min(na-k-g, nb-m-f) <= 3 for na, nb, _ in options
                       if max(na-a, nb-b) <= 1)
    return counts


def verify(results, profiles):
    """Check both tables and the subdivision in Proposition 3 against the text."""
    tex = Path(__file__).with_name("sixty_three.tex").read_text(encoding="utf-8")
    columns = ["full exact owners simultaneous small three four five exception".split(),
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
    second, third = profiles["square"], profiles["mixed"]
    assert total == results[32][0]["five"]
    assert f"the {total} rows give respectively {total-second-third}, {second} and {third}" in tex


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    profiles = Counter()
    results = {d: (two(d, profiles), larger(d)) for d in range(32, 38)}
    for d, values in results.items():
        print(d, *map(dict, values))
    print(profiles)
    verify(results, profiles)
