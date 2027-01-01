"""Integer implications for forty_one.tex. Run with Python 3.10 or later and assertions enabled."""

from collections import Counter
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product

from check_sixty import attachments
from check_thirty_five import two_rows, pairs
from check_thirty_two import oriented
from check_thirty_eight import refined_fan
from check_twenty_three import eta, fan, lower

Q = 41


@lru_cache(None)
def sizes(d, a, b, eu, ev, r, s):
    """Possible full sizes after restriction to the least maximizer."""
    out = []
    if max(eu, ev) > 14:
        return out
    for na, nb in product(range(max(a+r, 55), 58), range(max(b+s, 55), 58)):
        if ((na, nb) == (a, b)) != (d == Q):
            continue
        if (na == a and eu != 14) or (nb == b and ev != 14):
            continue
        if not r+s and (na > a and eu == 14 or nb > b and ev == 14):
            continue
        if any(min(na-i, nb-j) >= 55 for i, j, _, _ in attachments(Q, na, nb, 14, 14)):
            out.append((na, nb))
    return out


def two(d, unrestricted=False):
    counts = Counter()
    for row, aux, mates, places in two_rows(d, Q):
        h, a, b, k, c, x, y, u, v, r, s = row
        m = h-k
        ia, ib, eu, ev = aux
        ra, rb, ea, eb = mates
        i, j, bu, bv = places
        if not unrestricted:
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
        elif unrestricted:
            if d == 36:
                assert local and min(wa, wb) <= 3
                if min(wa, wb) == 3:
                    assert not r+s and ia == ib == rb == 1
                    assert i == ra and j == rb and ea == eb == 3
                if r+s:
                    assert (r, s) == (0, 1) and left and not ea+eb
                    assert ib <= 1 and bu-ra <= 2 and i == ra and j == rb
                    key = "direct"
                elif min(bu, bv) <= 1 and max(bu, bv) <= 3:
                    key = "places"
                elif (bu == 2*i+eta(b+i)-ev and bv == 2*j+eta(a+j)-eu and (
                        not bu and bv <= 7 and i+j <= 3 or not bv and bu <= 7 and i+j <= 3 or
                        (i, j, bu, bv) in ((1, 1, 2, 2), (1, 2, 2, 4), (2, 1, 4, 2)))):
                    key = "places"
                elif not bu and ia == 5 and not ib+ra+rb+ea+i and j == eb <= 2:
                    assert left
                    key = "private"
                elif (i-ra)*(bu >= 3)+(j-rb)*(bv >= 3) > 1:
                    assert (i, j, ra, rb, bu, bv) == (2, 2, 1, 1, 3, 3)
                    assert bu == 2*i+eta(b+i)-ev and bv == 2*j+eta(a+j)-eu
                    key = "mixed"
                else:
                    ca = bu-max(ra, 2*(i>ra))
                    cb = bv-max(rb, 2*(j>rb))
                    costs = ((6, 0), (0, 6), (3, 3), (4, 1), (1, 4), (2, 2))
                    if not any(ca >= aa and cb >= bb for aa, bb in costs):
                        key = "list"
                    elif not ea+eb:
                        assert ia == ib == 1 and bu == bv == 2 and not i+j
                        key = "thin"
                    else:
                        assert left and right and ea == eb == slack == 2
                        assert i == ra == 0 and j == rb
                        assert (ia, ib, bu, bv, rb) in (
                            (2, 2, 2, 2, 0), (3, 3, 3, 3, 0), (6, 0, 0, 6, 0),
                            (2, 3, 3, 2, 0), (3, 2, 2, 3, 0), (2, 3, 2, 3, 1))
                        key = "square"
            elif min(wa, wb) > (2 if d <= 38 else 3):
                assert left and right and i == ra and j == rb
                assert ia == ib == rb == 1 and wa == wb == (3 if d == 37 else 4)
                assert d in (37, 39, 40)
                key = "wide"
            elif local:
                if d == 37 and r+s:
                    assert (r, s, c, k, m, u, v) == (0, 1, 41, 11, 13, 0, 0)
                    assert a == 52 and ia+eu == 18 and ib+ev == 14
                    assert left and ra <= 2 and ib <= 1 and not ea+eb+rb
                    key = "grow"
                elif d == 38 and r+s:
                    assert i == ra and j == rb and max(ia, ib) <= 2 and min(fa, fb) >= 0
                    assert max(ia, ib) <= 1 or (ia, ib, r, s) == (2, 0, 1, 0)
                    key = "entry"
                elif d == 39 and r+s:
                    if min(eu, ev) < 14 or min(a, b) < 54 or max(r+rb, s+ra) > 1:
                        key = "gap"
                    else:
                        assert (r, s) == (0, 1) and min(wa, wb) <= 2 and min(fa, fb) >= 0
                        key = "outside"
                else:
                    assert d > 37 or i+j-ra-rb <= 3
                    key = "local"
            elif not eb:
                assert left and not s+ra+rb and ia == 4 and ea == 2
                assert d >= 39 or (d == 38 and slack == 0)
                key = "two paths"
            else:
                assert d == Q and left and not s+ra+rb and slack == 0
                assert (ia, ea, eb) == (4, 2, 1)
                key = "tight"
        elif all(min(na-k-c, nb-m-c) <= 3 and (
                full or left and min(na-k-c, ia//2) <= 1
                or right and min(nb-m-c, ib//2) <= 1
                or not r+s and max(fa, fb) >= -1
                and min(na-k-c, ia//2) == min(nb-m-c, ib//2) == 0)
                for na, nb in choices):
            key = "full"
        elif d <= 37 and r+s:
            assert (r, s, c, k, m, u, v) == (0, 1, 41, 11, 13, 0, 0)
            assert (a, ia, eu, ib+ev) == (52, 5, 13, 14)
            assert left and ra <= 2 and ib <= 1 and not ea+eb+rb
            key = "grow"
        elif not local:
            assert d == Q and left and not s+ra+rb+eb
            assert ia == 4 and ea == 2
            key = "two paths"
        else:
            assert min(wa, wb) <= (2 if d <= 38 else 3)
            if d == 36:
                assert not r+s
                if min(bu, bv) <= 1 and max(bu, bv) <= 3:
                    key = "places"
                elif ((bu == 0 and bv <= 7 and j > 0)
                      or ((bu, bv) in ((2, 2), (2, 4)) and i > 0)):
                    assert bu == 2*i+eta(b+i)-ev and bv == 2*j+eta(a+j)-eu
                    assert (not bu and i+j <= 3) or (i, j, bu, bv) in ((1, 1, 2, 2), (1, 2, 2, 4))
                    key = "places"
                elif not bu and bv > 7:
                    assert (a, b, ia, ib, i, eu, ev) in ((52, 55, 5, 0, 0, 13, 14),
                                                        (52, 56, 5, 0, 0, 13, 14))
                    assert not ra+rb+ea+wb and j <= 2 and left
                    key = "private"
                else:
                    assert not i+j+ra+rb, (row, aux, mates, places)
                    if not ea+eb:
                        assert ia == ib == 1 and bu == bv == 2
                        counts["thin"] += 1
                        continue
                    assert left and right
                    assert slack == 2 and ea == eb == 2
                    assert (ia, ib, bu, bv) in ((2, 2, 2, 2), (3, 3, 3, 3), (6, 0, 0, 6))
                    key = "square"
            elif d == 38 and r+s:
                assert i == ra and j == rb and max(ia, ib) <= 2 and min(fa, fb) >= 0
                assert max(ia, ib) <= 1 or (ia, ib, r, s) == (2, 0, 1, 0)
                key = "entry"
            else:
                if d == 37:
                    assert not r+s and i+j-ra-rb <= 3
                if d == 39 and r+s:
                    assert min(eu, ev) < 14 or min(a, b) < 54 or max(r+rb, s+ra) > 1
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
                        elif ta == tb == 0 and (fa >= -1 and ba <= 1 or fb >= -1 and bb <= 1):
                            profiles["dummy"] += 1
                        else:
                            assert d == Q and spare == 0 and max(pa, pb) <= 1
                            if fa >= 0:
                                assert da <= 1 and ba <= 1 or da == 0 and ba <= 2
                                profiles["tight"] += 1
                            else:
                                assert da == db == 0 and ua == va == 1 and zb == 1
                                profiles["exchange"] += 1


def larger(d, unrestricted=False):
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
                   if bu >= s and bv >= r and (unrestricted or sizes(d, a, b, eu, ev, r, s))}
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
                assert not r+u+v and s == 1 and c-f <= 2 and slack == 0
            else:
                assert d == 39 and not u and v <= 1 and c-f <= 2 and min(a, b) <= 53
            key = "omit"
        elif d == Q or d >= 38 and (u+v or width > 3):
            assert d > 38 or width <= (2 if unrestricted else 1)
            refine(row, profiles, options, d, d < Q)
            key = "refine"
        else:
            assert width <= (2 if d <= 38 else 3)
            if d <= 37:
                for eu, ev, _, _ in options:
                    for places in attachments(d, a, b, eu, ev):
                        if d == 36:
                            assert min(places[2:]) <= 1 and max(places[2:]) <= 3
                        else:
                            assert (sum(places[:2]) <= 3 or
                                    unrestricted and places[0:2] == (1, 3) and places[2] <= 2)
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


@lru_cache(None)
def triples(mask):
    """All ways to take three distinct occurrences in one list."""
    bits = (1 << j for j in range(mask.bit_length()) if mask >> j & 1)
    return tuple(sum(group) for group in combinations(bits, 3))


def reservation_check(lists, paired):
    """Compare the inequalities with direct search, distinguishing end occurrences."""
    criterion = True
    for k in range(len(lists), 0, -1):
        for subset in combinations(lists, k):
            union = 0
            for mask in subset:
                union |= mask
            if union.bit_count() < 3*k-1:
                return "outside hypothesis"
            blocked = sum((union & path) == path and
                          sum(bool(mask & path) for mask in subset) == 1
                          for path in paired)
            if union.bit_count()-blocked < 2*k:
                criterion = False

    # Try every choice of the one vertex allowed to take a pair. Any
    # solution consisting entirely of triples can drop one occurrence.
    def search(remaining, used=0):
        if len(remaining) == 1:
            free = remaining[0] & ~used
            return free.bit_count() >= 2 and free not in paired
        return any(search(remaining[1:], used | group)
                   for group in triples(remaining[0] & ~used))

    exists = any(search(lists[:i]+lists[i+1:]+(mask,)) for i, mask in enumerate(lists))
    assert criterion == exists, (lists, paired, exists)
    return "feasible" if exists else "obstructed"


def small_reservations():
    """Independent finite examples for Section 7. The proof uses no size bound."""
    result = Counter()
    for n, slots in ((1, 4), (2, 6), (3, 8)):
        pool = [mask for mask in range(1 << slots)
                if 2 <= mask.bit_count() <= (3 if n == 3 else slots)]
        for count in range(slots//2+1):
            paired = {3 << (2*j) for j in range(count)}
            for lists in combinations_with_replacement(pool, n):
                result[reservation_check(lists, paired)] += 1
    return result


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to check the proof.")
    assert lower(42) == 56 and 43+2*eta(lower(43)) == 71
    assert attachments(42, 56, 56, 14, 14) == [(0, 0, 0, 0)]
    assert attachments(42, 56, 57, 14, 14) == [(0, 1, 0, 2)]
    assert attachments(42, 57, 57, 14, 14) == [(0, 0, 1, 1)]
    print("Reservation checks", small_reservations(), flush=True)
    for d in range(36, Q+1):
        print(d, two(d), *larger(d), flush=True)
    for d in range(36, Q+1):
        small = two(d, True)
        print("No sharing bound", d, small, *larger(d, True), flush=True)
