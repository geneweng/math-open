"""Integer implications for forty_two.tex. Run with Python 3.10 or later and assertions enabled."""

from collections import Counter
from functools import lru_cache
from itertools import product

from check_sixty import attachments
from check_thirty_five import two_rows, pairs
from check_thirty_two import oriented
from check_thirty_eight import refined_fan
from check_twenty_three import eta, fan, lower

Q = 42


@lru_cache(None)
def sizes(d, a, b, eu, ev, r, s):
    """Possible full sizes after restriction to the least maximizer."""
    out = []
    if max(eu, ev) > 14:
        return out
    for na, nb in product(range(max(a+r, 56), 58), range(max(b+s, 56), 58)):
        if ((na, nb) == (a, b)) != (d == Q):
            continue
        if (na == a and eu != 14) or (nb == b and ev != 14):
            continue
        if not r+s and (na > a and eu == 14 or nb > b and ev == 14):
            continue
        if any(min(na-i, nb-j) >= 56 for i, j, _, _ in attachments(Q, na, nb, 14, 14)):
            out.append((na, nb))
    return out


def easy(p, a, b, eu, ev):
    """The place tests that apply independently of the gap."""
    i, j, bu, bv = p
    if min(bu, bv) <= 1 and max(bu, bv) <= 3:
        return True
    if bu != 2*i+eta(b+i)-ev or bv != 2*j+eta(a+j)-eu:
        return False
    return ((min(bu, bv) == 0 and max(bu, bv) <= 7 and i+j <= 3) or
            p in ((1, 1, 2, 2), (1, 2, 2, 4), (2, 1, 4, 2)))


LIST = {(0, 1, 0, 5), (1, 0, 2, 3), (0, 1, 3, 2), (1, 1, 3, 3), (0, 0, 2, 2)}


def local_extension(d, row, aux, mates, places, choices, fa, fb):
    h, a, b, k, c, x, y, u, v, r, s = row
    ia, ib, eu, ev = aux
    ra, rb, ea, eb = mates
    i, j, bu, bv = places
    if d == 41:
        return "gap one"
    if d == 40:
        if not r+s:
            return "strict"
        assert (r, s, a, ia, ib, ea, eb) == (0, 1, 56, 2, 0, 0, 0)
        assert fa >= -1 and fb >= 0
        assert (b == 55 and all(nb == 57 for _, nb in choices)) or (b == 56 and not ra+rb)
        return "outside"
    if d in (38, 39):
        if not r+s:
            if d == 38:
                assert i+j-ra-rb <= 3 or min(bu, bv) <= 2
            return "greatest"
        assert min(fa, fb) >= 0
        if d == 39:
            assert min(bu, bv) <= 1 and max(bu, bv) <= 3
            assert not bu*bv or (bu, bv, r, s, ia, ib) == (1, 1, 1, 1, 1, 1)
        else:
            assert i == ra and j == rb
            assert max(ia, ib) <= 1 or (ia, ib, r, s) == (2, 0, 1, 0)
            assert easy(places, a, b, eu, ev) or (
                places == (0, 0, 2, 2) and (ea, eb, ia, ib, r, s) == (0, 0, 1, 1, 1, 1))
        return "entry"
    assert d in (36, 37)
    if r+s:
        assert (r, s, ia, ea, eb, j, rb) == (0, 1, 5, 0, 0, 0, 0)
        assert min(fa, fb) >= 0 and i == ra and ib <= 1
        assert bu <= 3 and bu-ra <= 2 and bv <= 5
        return "direct"
    if easy(places, a, b, eu, ev):
        return "places"
    if d == 37 and places in LIST:
        assert not i or eta(b+1) >= ev
        assert not j or eta(a+1) >= eu
        return "list"
    if bv == 11:
        assert (d, i, j, eb, ia, ib, ra, rb, ea, bu) == (36, 0, 2, 2, 5, 0, 0, 0, 0, 0)
        assert all(nb == b and na-a == 4 for na, nb in choices) and fa >= 0
        return "private"
    assert not i+j+ra+rb and ea == eb
    if not ea:
        assert (d, ia, ib, bu, bv) == (36, 1, 1, 2, 2)
        return "thin"
    assert ea == d-h-2-eta(c) == 2 and min(fa, fb) >= 0
    assert (d, ia, ib, bu, bv) in ((36, 2, 2, 2, 2), (36, 3, 3, 3, 3),
                                    (37, 3, 1, 1, 4), (37, 4, 0, 1, 4))
    return "square"


def large_extension(d, row, option, isolates, extras):
    """Keep the places associated with each feasible side cost."""
    h, a, b, k, c, x, y, u, v, r, s = row
    eu, ev, bu, bv = option
    za, zb, ma, mb = isolates
    pa, pb, ib = extras
    for p in attachments(d, a, b, eu, ev):
        if p[2:] != (bu, bv):
            continue
        i, j = p[:2]
        if i > pa+za+ma or j > pb+zb+mb:
            continue
        if d == 38:
            assert i+j <= 3
        if d >= 38 or easy(p, a, b, eu, ev):
            continue
        assert d == 37
        assert not i or eta(b+1) >= ev
        assert not j or eta(a+1) >= eu
        if p not in LIST:
            assert p in ((0, 0, 1, 4), (0, 1, 2, 4))
            assert a-k-c+ib+ma <= 1


def two(d):
    extensions = Counter()
    counts = Counter()
    for row, aux, mates, places in two_rows(d, Q):
        h, a, b, k, c, x, y, u, v, r, s = row
        m = h-k
        ia, ib, eu, ev = aux
        ra, rb, ea, eb = mates
        i, j, bu, bv = places
        choices = [(na, nb) for na, nb in sizes(d, a, b, eu, ev, r, s)
                   if min(na-a-r-rb, nb-b-s-ra, na-k-c, nb-m-c,
                          14-c+ia+3*k-eta(na-k), 14-c+ib+3*m-eta(nb-m)) >= 0]
        if not choices:
            continue
        fa = min(fan(x, u, n)-3*n for n in range(1, k-r+1))
        fb = min(fan(y, v, n)-3*n for n in range(1, m-s+1))
        left, right = fa >= 0 and not r, fb >= 0 and not s
        full = left and (right or pairs(ia, ib)) or right and pairs(ib, ia)
        strong = left and (right or ia == 0) or right and ib == 0
        wa, wb = ea+ra-i, eb+rb-j
        slack = d-h-2-eta(c)
        la, lb = min(wa, (ia-ra)//2), min(wb, (ib-rb)//2)
        local = (fa >= 0 and (fb >= 0 or pairs(ia, ib) or la <= 1)
                 or fb >= 0 and (pairs(ib, ia) or lb <= 1)
                 or max(fa, fb) >= -1 and la == lb == 0)
        if full and slack <= 1:
            key = "slack"
        elif full and wa == wb == 0 and not (ra*ea+rb*eb):
            key = "owners"
        elif strong and not i+j and max(ea, eb) <= 1:
            key = "simultaneous"
        elif full and slack == 2 and min(wa, wb, 4*eta(c)+1-c) <= 1:
            key = "cross"
        elif all(min(na-k-c, nb-m-c) <= 3 and (
                full or left and min(na-k-c, ia//2) <= 1
                or right and min(nb-m-c, ib//2) <= 1
                or not r+s and max(fa, fb) >= -1
                and min(na-k-c, ia//2) == min(nb-m-c, ib//2) == 0)
                for na, nb in choices):
            key = "full"
        else:
            assert local and min(wa, wb) <= 2
            if d == Q:
                assert (i, j, ia, ib, ea, eb, wa, wb) == (1, 0, 4, 2, 2, 0, 1, 0)
                assert left
                key = "isolate"
            else:
                extensions[local_extension(d, row, aux, mates, places, choices, fa, fb)] += 1
                key = "local"
        counts[key] += 1
    print(d, "M=2", dict(counts), dict(extensions))
    return counts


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
                        # Count only one root for each nonempty class of
                        # missing mates. Several senders can share a root.
                        need_a = ib-zb-mb-2*db+2*pa+eta(c+pa)-eta(c)-pb
                        need_b = ia-za-ma-2*da+2*pb+eta(c+pb)-eta(c)-pa
                        spare = budget-da-db
                        possible = [
                            (eu, ev, bu, bv) for eu, ev, bu, bv in options
                            if 0 <= cu-eu <= bv-bool(mb) and 0 <= cv-ev <= bu-bool(ma)
                            and need_a <= bu-(cv-ev)+spare
                            and need_b <= bv-(cu-eu)+spare
                        ]
                        if not possible:
                            profiles["cut"] += 1
                            continue
                        assert min(pa, pb) <= 3
                        if d <= 39:
                            for option in possible:
                                large_extension(d, row, option, (za, zb, ma, mb), (pa, pb, ib))
                        ta, tb = min(da+pa, (ia-za-ma)//2), min(db+pb, (ib-zb-mb)//2)
                        ba, bb = min(va, za), min(ua, zb)
                        fa = min(refined_fan(n, cx, ua, zb+mb)-3*n for n in range(1, k+1))
                        fb = min(refined_fan(n, cy, va, za+ma)-3*n for n in range(1, m+1))
                        if min(fa, fb) >= 0:
                            profiles["triples"] += 1
                        elif (fa >= 0 and (ta <= 1 and ba <= 1 or ta == 0 and ba == 2)
                              or fb >= 0 and (tb <= 1 and bb <= 1 or tb == 0 and bb == 2)):
                            profiles["pairs"] += 1
                        elif ta == tb == 0 and (fa >= -1 and ba <= 1 or fb >= -1 and bb <= 1):
                            profiles["dummy"] += 1
                        else:
                            assert d == Q
                            if not ta+tb and ua <= 1 and ba <= 1:
                                profiles["exchange"] += 1
                                continue
                            assert pa == 1 and not pb+db
                            owners_a, owners_b = ib-zb, ia-za-2*da
                            if b == 56:
                                assert a == 57 and cv < 16 and owners_b > owners_a
                                profiles["isolate"] += 1
                                continue
                            assert a == b == 57 and spare == 1 and not owners_a
                            assert cv == 14 and 14 <= cu <= 15 and owners_b == 17-cu
                            if fa >= 0:
                                assert da <= 1 and ba <= 1 or da == 0 and ba <= 2
                            else:
                                assert ua <= 1 and da == 0 and ba <= 1
                            profiles["extra"] += 1


def larger(d):
    counts, profiles = Counter(), Counter()
    for row in sorted(set(oriented(d, 3))):
        h, a, b, k, c, x, y, u, v, r, s = row
        m = h-k
        f, g = fan(x, u, k-r, False), fan(y, v, m-s, False)
        if f > b-m+s or g > a-k+r or (d == Q and r+s):
            continue
        z = lower(d)
        options = {(eu, ev, bu, bv)
                   for eu, ev in product(range(eta(a), 2*b-z-d+1), range(eta(b), 2*a-z-d+1))
                   for _, _, bu, bv in attachments(d, a, b, eu, ev)
                   if bu >= s and bv >= r and sizes(d, a, b, eu, ev, r, s)}
        if not options:
            continue
        width = min(a-k+r-g, b-m+s-f)
        slack = d-h-3-eta(c)
        if slack <= 1 and not r+s+u+v:
            key = "slack"
        elif slack <= 1 and not r+u and (c-f <= 1 or v == 1 and c-f <= 3 and not s):
            key = "pairs"
        elif r+s:
            assert width <= 2 and not u
            if d == 38:
                assert not r+v+slack and s == 1 and c-f <= 2
            elif d == 39:
                assert v <= 1 and c-f <= 2 and r+s == 1
                assert all(max(bu, bv) <= 3 and (bu*bv == 0 or bu == bv == 1)
                           for _, _, bu, bv in options)
            else:
                assert d == 41 and width <= 1 and not v
            key = "omit"
        else:
            assert d > 39 or width <= 2
            refine(row, profiles, options, d, d < Q)
            key = "refine"
        counts[key] += 1
    print(d, "M>=3", dict(counts), dict(profiles))
    return counts, profiles


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for d in range(36, Q+1):
        small = two(d)
        large, profiles = larger(d)
        assert sum(small.values()) == (399, 375, 210, 115, 52, 27, 50)[d-36]
        assert sum(large.values()) == (60, 109, 132, 95, 15, 10, 102)[d-36]
        assert sum(profiles.values()) == (14, 175, 688, 438, 47, 0, 552)[d-36]
