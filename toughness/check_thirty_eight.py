"""Integer implications for thirty_eight.tex. Use Python 3 with assertions on."""

from collections import Counter
from itertools import product
from pathlib import Path

from check_thirty_five import pairs, two_rows
from check_sixty import attachments
from check_thirty_two import oriented
from check_twenty_three import eta, fan, lower

Q = 38
COLS = ("slack owners simultaneous cross early local omitted exceptional".split(),
        "slack pairs stars triple local refined".split())


def sizes66(d, a, b, eu, ev, r, s):
    """A least counterexample at 66 shared terminals has 53 vertices per side."""
    return (a+r <= 53 and b+s <= 53 and max(eu, ev) <= 13
            and ((a, b) == (53, 53)) == (d == 40)
            and (a < 53 or eu == 13) and (b < 53 or ev == 13)
            and (r+s or ((a == 53 or eu < 13) and (b == 53 or ev < 13))))


def two(d, q=Q):
    counts = Counter()
    for row, aux, mates, places in two_rows(d, q):
        h, a, b, k, c, x, y, u, v, r, s = row
        m = h-k
        ia, ib, eu, ev = aux
        ra, rb, ea, eb = mates
        i, j, bu, bv = places
        if q == 40:
            if not sizes66(d, a, b, eu, ev, r, s):
                continue
            if min(53-a-r-rb, 53-b-s-ra, 53-k-c, 53-m-c,
                   13-c+ia+3*k-eta(53-k), 13-c+ib+3*m-eta(53-m)) < 0:
                continue
        la = all(fan(x, u, n) >= 3*n for n in range(1, k-r+1))
        lb = all(fan(y, v, n) >= 3*n for n in range(1, m-s+1))
        left, right = la and not r, lb and not s
        wa, wb = ea+ra-i, eb+rb-j
        full = (left and (right or pairs(ia, ib))) or (right and pairs(ib, ia))
        local = (la and (lb or pairs(ia, ib))) or (lb and pairs(ib, ia))
        strong = (left and (right or ia == 0)) or (right and ib == 0)
        if full and d-h-2-eta(c) <= 1:
            counts["slack"] += 1
        elif full and wa == wb == 0 and not (ra*ea+rb*eb):
            counts["owners"] += 1
        elif strong and not i+j and max(ea, eb) <= 1:
            counts["simultaneous"] += 1
        elif full and d-h-2-eta(c) == 2 and min(wa, wb, 4*eta(c)+1-c) <= 1:
            counts["cross"] += 1
        elif q == 40:
            if full and min(53-k-c, 53-m-c) <= 3:
                counts["full"] += 1
            else:
                assert d == 36 and local and min(wa, wb) <= 2
                assert not r+s and i+j-ra-rb <= 3
                counts["local"] += 1
        elif q == 39:
            if local and min(wa, wb) <= 3 and (
                    d >= 38 or (d == 37 and (not r+s or max(r+rb, s+ra) > 1))
                    or (d <= 36 and not r+s and min(wa, wb) <= 2)):
                if d == 35:
                    assert i+j-ra-rb <= 3
                counts["local"] += 1
            elif d == 37 and r+s:
                assert local and min(wa, wb) <= 3
                assert ((full and min(a+1-k-c, b+1-m-c) <= 3)
                        or (left and a+1-k-c <= 1))
                counts["gap"] += 1
            elif d == 36 and r+s:
                assert (r, s, c, k, u, v) == (0, 1, 41, 11, 0, 0)
                assert eu-c+ia+3*k == 10
                counts["grow"] += 1
            elif d == 36 and min(wa, wb) == 3:
                assert local and (i, j, bu, bv) in {(1, 1, 2, 2), (0, 1, 1, 3)}
                assert i+j == ra+rb
                counts["wide"] += 1
            elif c == 39 or (d == 39 and k == m == 13 and c in (42, 43)):
                assert not r+s+ra+rb and min(wa, wb) <= 2
                assert all(fan(x, u, n) >= 3*n-1 for n in range(1, k+1))
                assert max(min(ea, ia//2), min(eb, ib//2)) == 0
                if d == 36:
                    assert not ea+eb
                counts["dummy"] += 1
            else:
                assert not r+s and left and d in (36, 38, 39)
                if ea <= 1 or ia-ra <= 3:
                    assert min(wa, wb) <= 2
                    counts["path"] += 1
                else:
                    assert c == 43 and ia == 4 and not eb+ra+rb
                    assert d-h-2-eta(c) == d-38 and d in (38, 39)
                    counts["ownersB"] += 1
        elif d <= 34:
            assert left and right and max(wa, wb) <= 2
            if d == 32:
                assert not ra+rb and (wa, wb) == (1, 0)
                assert (i, j, bu, bv) == (1, 0, 2, 0)
            else:
                assert i == ra == 0 and j == rb
                assert (bu, bv, j) in ((0, 2, 1), (0, 3, 2), (1, 1, 0),
                                        (0, 0, 0), (0, 1, 1))
            counts["early"] += 1
        elif local and min(wa, wb) <= 3:
            if d == 35:
                assert not r+s and min(wa, wb) <= 2
            if d == 36 and r+s and max(r+rb, s+ra) <= 1:
                assert min(a+1-k-c, b+1-m-c) <= 3
                assert full or (left and a+1-k-c <= 1)
                counts["omitted"] += 1
            else:
                counts["local"] += 1
        else:
            assert d >= 36 and not r+s+ra+rb
            if c == 39:
                assert a == b == 51 and k == m == 12 and x == y == 39
                assert ia == ib == u == v == 1 and ea == eb == 0
                assert all(fan(x, u, n) >= 3*n-1 for n in range(1, k+1))
            elif c == 41:
                assert d == 36 and left and not ib+ea
            else:
                assert d == Q and left and not eb and d-h-2 == eta(c)
                assert (c, ia, ib) in ((43, 4, 1), (43, 4, 2))
            counts["exceptional"] += 1
    return counts


def refined_fan(n, base, allowance, isolated):
    loss = min(allowance, isolated)
    return max(3, 3*n-allowance-loss+eta(base+n-loss)-eta(base))


def refine(row, profiles, options, d, proper=False):
    """Split the allowances into actual side costs and surplus deficit."""
    h, a, b, k, c, x, y, u, v, r, s = row
    assert not r+s
    m = h-k
    f, g = fan(x, u, k, False), fan(y, v, m, False)
    costs = {(eu+lv, ev+lu) for eu, ev, bu, bv in options
             for lu in range(bu+1) for lv in range(bv+1)}
    for du, dv in product(range(u+1), range(v+1)):
        budget = d-h-3-du-dv-eta(c)
        if budget < 0:
            continue
        for cu, cv in sorted(costs):
            wb, wa = cu+3*k-eta(x)-u+du, cv+3*m-eta(y)-v+dv
            for za, zb in product(range(wa-g+1), range(wb-f+1)):
                ib, ia = c-wa+za, c-wb+zb
                # A missing light mate increases the component count on the
                # opposite side, but does not give the sender weight two.
                limits = (ia-za, ib-zb) if proper else (0, 0)
                for ma, mb in product(*(range(z+1) for z in limits)):
                    cx, cy = a-k+zb+mb, b-m+za+ma
                    ua, va = u-du+eta(x)-eta(cx), v-dv+eta(y)-eta(cy)
                    if min(ia-za, ib-zb, c-ia-ib, ua, va, cx-x, cy-y) < 0:
                        continue
                    if (refined_fan(k, cx, ua, zb+mb) > wb-zb or
                            refined_fan(m, cy, va, za+ma) > wa-za):
                        continue
                    for da, db in product(range(budget+1), repeat=2):
                        if da+db > budget or 2*da > ia-za-ma or 2*db > ib-zb-mb:
                            continue
                        pa, pb = cx-c+db, cy-c+da
                        if min(pa, pb) < 0:
                            continue
                        if d == 40:
                            assert not proper and options == {(13, 13, 0, 0)}
                            demand_b = ia-za-2*da+2*pb+eta(c+pb)-eta(c)
                            demand_a = ib-zb-2*db+2*pa+eta(c+pa)-eta(c)
                            if max(demand_b-pa, demand_a-pb) > budget-da-db:
                                profiles["cut"] += 1
                                continue
                        assert min(pa, pb) <= 3
                        bound = min(da+pa, (ia-za-ma)//2)
                        double = min(va, za)
                        surplus = min(refined_fan(n, cx, ua, zb+mb)-3*n
                                      for n in range(1, k+1))
                        if (surplus >= 0 and ((bound <= 1 and double <= 1)
                                              or (bound == 0 and double == 2))):
                            profiles["one"] += 1
                        elif (surplus >= -1 and double <= 1
                              and bound == min(db+pb, (ib-zb-mb)//2) == 0):
                            profiles["both"] += 1
                        elif surplus >= 0 and all(
                                refined_fan(n, cy, va, za+ma) >= 3*n for n in range(1, m+1)):
                            profiles["triples"] += 1
                        else:
                            assert d == 39 and not proper and c == 41
                            assert da+db == budget and not db+pa
                            demand = ia-za-2*da+2*pb+eta(c+pb)-eta(c)
                            supply = max(pa+bv-(cu-eu) for eu, ev, bu, bv in options
                                         if 0 <= cu-eu <= bv and 0 <= cv-ev <= bu)
                            assert demand > supply
                            profiles["cut"] += 1


def larger(d, profiles, q=Q):
    counts = Counter()
    for row in sorted(set(oriented(d, 3))):
        h, a, b, k, c, x, y, u, v, r, s = row
        m = h-k
        f, g = fan(x, u, k-r, False), fan(y, v, m-s, False)
        if f > b-m+s or g > a-k+r or (q == d and r+s):
            continue
        z = lower(d)
        options = {(eu, ev, bu, bv)
                   for eu, ev in product(range(eta(a), 2*b-z-d+1),
                                         range(eta(b), 2*a-z-d+1))
                   for _, _, bu, bv in attachments(d, a, b, eu, ev)
                   if bu >= s and bv >= r
                   and (q != 40 or sizes66(d, a, b, eu, ev, r, s))}
        if not options:
            continue
        slack = d-h-3-eta(c)
        if not u:
            assert all(fan(x, u, n, False) >= 3*n for n in range(1, k-r+1))
        if not v:
            assert all(fan(y, v, n, False) >= 3*n for n in range(1, m-s+1))
        if slack <= 1 and not r+s+u+v:
            counts["slack"] += 1
        elif slack <= 1 and not r+u and (c-f <= 1 or (v == 1 and c-f <= 3 and not s)):
            counts["pairs"] += 1
        elif q == 40 and d == 38:
            assert not r+u+v and s == 1 and c-f <= 2
            assert min(a-k-g, b-m+s-f) <= 3
            assert min(53-k-g, 53-m-f) <= 3
            counts["gap"] += 1
        elif q == 40 and d == 39:
            assert not u and v <= 1 and c-f <= 2
            assert min(a-k+r-g, b-m+s-f) <= 3
            counts["gap"] += 1
        elif d == 34:
            assert not r+s+u+slack and v == 1 and a-k == c == g == 37
            assert c-f == 4 and m == 12 and y == 37 and eta(b) >= 12
            counts["stars"] += 1
        elif d >= 38 and not r+s and (u+v or min(a-k-g, b-m-f) > 3):
            refine(row, profiles[d] if q == 39 else profiles, options, d, d < q)
            counts["refined"] += 1
        elif q == 39 and r+s:
            assert d == 38 and not u+v and min(a-k+r-g, b-m+s-f) <= 3
            counts["omitted"] += 1
        else:
            assert d >= 35 and not r+s and min(a-k-g, b-m-f) <= (2 if q-d >= 3 else 3)
            if q == 40 and d <= 37:
                assert not r+s and min(a-k-g, b-m-f) <= (1 if d == 35 else 2)
                for eu, ev in {(p, q0) for p, q0, _, _ in options}:
                    for i, j, bu, bv in attachments(d, a, b, eu, ev):
                        assert i+j <= 3
                        if d == 35:
                            assert eu == ev == 12
                            assert (i, j, bu, bv) in {
                                (0, 0, 0, 0), (0, 1, 0, 2), (0, 2, 0, 4),
                                (1, 0, 2, 0), (0, 0, 1, 1), (1, 1, 2, 2),
                                (0, 0, 0, 3), (0, 1, 1, 3)}
                            if bu == 2 or bv in (2, 4):
                                assert bu == 2*i and bv == 2*j
                                assert eta(b+i) == ev and eta(a+j) == eu
            if q == 39 and q-d == 4:
                assert min(a-k-g, b-m-f) <= 1
                assert all(i+j <= 3 for eu, ev, _, _ in options
                           for i, j, bu, bv in attachments(d, a, b, eu, ev))
            if not u+v:
                counts["triple"] += 1
            else:
                assert d < q
                if not u and c-f <= 1:
                    pass
                elif not u and c-f <= 3 and all(
                        fan(y, v, n, False) >= 2*n+1 for n in range(1, m+1)):
                    pass
                elif c == g == 37 and v == 1 and slack <= 1:
                    assert a-k == 37 or (a-k == 38 and c-f <= 2)
                    assert not u or (u == 1 and x == a-k == 37)
                else:
                    assert d == 37 and not u and v == 1 and not slack
                    assert g == 40 and a-k <= 41
                counts["local"] += 1
    return counts


def next_case():
    profiles = {38: Counter(), 39: Counter()}
    rows = []
    names = "local gap grow wide dummy path ownersB".split()
    for d in range(35, 40):
        a, b = two(d, 39), larger(d, profiles, 39)
        assert set(a) <= set(COLS[0][:4]+names)
        assert set(b) <= set(COLS[1]+["omitted"]) and not b["stars"]
        rows.append((d, sum(a.values()), *(a[key] for key in names), sum(b.values()),
                     b["local"]+b["triple"], b["omitted"], b["refined"]))
    assert profiles[38] == Counter(one=300, both=23)
    assert profiles[39] == Counter(one=204, both=10, cut=9, triples=2)
    print("At deficiency 39", rows, profiles)
    return rows


def shared66():
    profiles = Counter()
    rows = []
    for d in range(35, 41):
        a, b = two(d, 40), larger(d, profiles, 40)
        assert set(a) <= set(COLS[0][:4]+["full", "local"])
        assert set(b) <= set(COLS[1]+["gap"]) and not b["stars"]
        rows.append((d, sum(a.values()), a["full"], a["local"], sum(b.values()),
                     b["local"]+b["triple"], b["gap"], b["refined"]))
    assert profiles == Counter(one=23, both=2, cut=10)
    print("At 66 shared terminals", rows, profiles)
    return rows


def check_owner_edges():
    """Small-instance check of the edge replacement in Lemma 8, sigma=1."""
    count = 0
    for owners_a, extras_a, owners_b in product(range(4), range(4), range(5)):
        senders = range(owners_a+extras_a)
        # None stands for a distinct terminal or temporary leaf at its user.
        for targets in product([None, *senders], repeat=owners_b):
            entered = [a for a in targets if a is not None]
            if len(set(entered)) != len(entered) or sum(a < owners_a for a in entered) > 1:
                continue
            for exceptional in [None, *product(senders, range(owners_b))]:
                chosen = list(targets)
                if exceptional is not None:
                    a, b = exceptional
                    if a not in chosen:
                        chosen[b] = a
                for a in senders:
                    assert chosen.count(a) <= 1
                    demand = 2 - (a < owners_a)
                    available = demand - (exceptional is not None and exceptional[0] == a)
                    assert 0 <= demand-chosen.count(a) <= available
                count += 1
    assert count == 44136
    print("Small owner assignments verified:", count)


def check_rounding():
    """Check the low-order cases of Corollary 11 up to t=68."""
    assert lower(41) == 55 and 41+2*eta(lower(41)) == 69
    low = set()
    for ea, eb in product(range(13, 16), repeat=2):
        if 40+ea+eb > 68:
            continue
        for a, b in product(range(lower(40), 4*ea+2), range(lower(40), 4*eb+2)):
            for i, j, _, _ in attachments(40, a, b, ea, eb):
                if 40+ea+eb <= 67 or min(a-i, b-j) < 54:
                    low.add((a, b, i, j, ea, eb))
                else:
                    assert ea == eb == 14 and 54 <= min(a, b) <= max(a, b) <= 57
    assert low == {(53, 53, 0, 0, 13, 13)}
    print("Rounding verified")


def verify(results, profiles):
    tex = Path(__file__).with_name("thirty_eight.tex").read_text(encoding="utf-8")
    tables = tex.split(r"\begin{tabular}")[1:]
    assert len(tables) == len(COLS)+2
    for index, table in enumerate(tables):
        rows = [tuple(map(int, line.removesuffix("\\\\").split("&")))
                for line in table.split(r"\end{tabular}")[0].splitlines()
                if line[:1].isdigit()]
        if index >= len(COLS):
            assert rows == (next_case() if index == len(COLS) else shared66())
            print("Table", index+1, "verified")
            continue
        names = COLS[index]
        expected = []
        for d, counts in results.items():
            assert not set(counts[index]).difference(names)
            expected.append((d, *(counts[index][name] for name in names)))
        assert rows == expected, (rows, expected)
        print("Table", index+1, "verified,", sum(sum(row[1:]) for row in rows), "tuples")
    assert f"${profiles['one']}$ and ${profiles['both']}$" in tex


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    profiles = Counter()
    results = {d: (two(d), larger(d, profiles)) for d in range(32, Q+1)}
    for index, names in enumerate(COLS):
        for d, counts in results.items():
            print(" & ".join(map(str, (d, *(counts[index][name] for name in names)))) + r"\\")
    print(profiles)
    verify(results, profiles)
    check_owner_edges()
    check_rounding()
