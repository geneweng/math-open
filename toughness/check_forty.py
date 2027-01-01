"""Integer implications for forty.tex. Run with Python 3 and assertions enabled."""

from collections import Counter
from itertools import product

from check_sixty import attachments
from check_thirty_five import two_rows, pairs
from check_thirty_two import oriented
from check_thirty_eight import refined_fan
from check_twenty_three import eta, fan, lower

Q = 40


def small_places(a, b, eu, ev, places):
    """Cases in the extension with no bound on outside repetitions."""
    i, j, bu, bv = places
    if min(bu, bv) <= 1 and max(bu, bv) <= 3:
        return
    assert bu == 2*i+eta(b+i)-ev and bv == 2*j+eta(a+j)-eu
    if min(bu, bv):
        assert (i, j, bu, bv) == (1, 1, 2, 2)
    else:
        assert max(bu, bv) <= 7 and i+j <= 3


def two(d):
    counts = Counter()
    for row, aux, mates, places in two_rows(d, Q):
        h, a, b, k, c, x, y, u, v, r, s = row
        m = h-k
        ia, ib, eu, ev = aux
        ra, rb, ea, eb = mates
        i, j, bu, bv = places
        fa = min(fan(x, u, n)-3*n for n in range(1, k-r+1))
        fb = min(fan(y, v, n)-3*n for n in range(1, m-s+1))
        left, right = fa >= 0 and not r, fb >= 0 and not s
        full = left and (right or pairs(ia, ib)) or right and pairs(ib, ia)
        strong = left and (right or ia == 0) or right and ib == 0
        wa, wb = ea+ra-i, eb+rb-j
        slack = d-h-2-eta(c)
        la, lb = min(ea, (ia-ra)//2), min(eb, (ib-rb)//2)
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
        elif d == 35:
            assert not r+s and min(wa, wb) <= 2 and local
            small_places(a, b, eu, ev, places)
            key = "places"
        elif d <= 37 and r+s:
            assert (r, s, c, k, m, u, v) == (0, 1, 41, 11, 13, 0, 0)
            assert eu-c+ia+3*k == 10 and left and ra <= 2 and ib <= 1
            assert ev-c+ib+3*m == 12 and not ea+eb
            key = "grow"
        elif min(wa, wb) > (3 if d >= 38 else 2):
            assert left and right and i == ra and j == rb
            assert ia == ib == rb == 1 and wa == wb == (4 if d == 39 else 3)
            key = "cycles"
        elif not local:
            assert d >= 38 and left and not s+ra+rb+eb
            assert ia == 4 and ea == 2
            key = "two paths"
        else:
            assert min(wa, wb) <= (2 if d <= 37 else 3)
            if d <= 37:
                assert not r+s
                if d == 36:
                    assert i+j-ra-rb <= 3
            if d == 38 and r+s:
                assert max(eu, ev) < eta(54)
            key = "local"
        counts[key] += 1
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
                        possible = any(
                            0 <= cu-eu <= bv-bool(mb) and 0 <= cv-ev <= bu-bool(ma)
                            and need_a <= bu-(cv-ev)+spare
                            and need_b <= bv-(cu-eu)+spare
                            for eu, ev, bu, bv in options)
                        if not possible:
                            profiles["cut"] += 1
                            continue
                        assert min(pa, pb) <= 3
                        ta, tb = min(da+pa, (ia-za-ma)//2), min(db+pb, (ib-zb-mb)//2)
                        ba, bb = min(va, za), min(ua, zb)
                        fa = min(refined_fan(n, cx, ua, zb+mb)-3*n for n in range(1, k+1))
                        fb = min(refined_fan(n, cy, va, za+ma)-3*n for n in range(1, m+1))
                        if min(fa, fb) >= 0:
                            profiles["triples"] += 1
                        elif (fa >= 0 and (ta <= 1 and ba <= 1 or ta == 0 and ba == 2)
                              or fb >= 0 and (tb <= 1 and bb <= 1 or tb == 0 and bb == 2)):
                            profiles["pairs"] += 1
                        else:
                            assert ta == tb == 0 and (fa >= -1 and ba <= 1 or fb >= -1 and bb <= 1)
                            profiles["dummy"] += 1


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
                   if bu >= s and bv >= r}
        if not options:
            continue
        width = min(a-k+r-g, b-m+s-f)
        slack = d-h-3-eta(c)
        if slack <= 1 and not r+s+u+v:
            key = "slack"
        elif slack <= 1 and not r+u and (c-f <= 1 or v == 1 and c-f <= 3 and not s):
            key = "pairs"
        elif r+s:
            assert width <= 3
            if d == 38:
                assert not r+u+v and s == 1 and c-f <= 2 and min(a+1-k-g, b+1-m-f) <= 3
            else:
                assert d == 39 and not u and v <= 1 and c-f <= 2
            key = "omit"
        elif d == Q or d >= 38 and (u+v or width > 3):
            refine(row, profiles, options, d, d < Q)
            key = "refine"
        else:
            assert width <= (2 if d <= 37 else 3)
            if d <= 36:
                for eu, ev, _, _ in options:
                    for places in attachments(d, a, b, eu, ev):
                        if d == 35:
                            assert width <= 1
                            small_places(a, b, eu, ev, places)
                        else:
                            assert sum(places[:2]) <= 3
            if u+v:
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
            key = "local"
        counts[key] += 1
    return counts, profiles


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to check the proof.")
    for d in range(35, Q+1):
        print(d, two(d), *larger(d), flush=True)
