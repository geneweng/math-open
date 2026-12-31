"""Necessary inequalities in sixty.tex. Run python3 toughness/check_sixty.py."""

from collections import Counter
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product

from check_thirty_two import oriented
from check_twenty_three import blocks, covers, eta, fan, lower


@lru_cache(None)
def attachments(d, a, b, eu, ev):
    """Isolates of W and places of attachment on its two sides."""
    out = []
    for i, j in product(range(a-lower(d)+1), range(b-lower(d)+1)):
        bu, bv = 2*a-b+j-d-ev, 2*b-a+i-d-eu
        if bu >= max(0, 2*i+eta(b+i)-ev) and bv >= max(0, 2*j+eta(a+j)-eu):
            out.append((i, j, bu, bv))
    return out


@lru_cache(None)
def colors(d, a, b, eu, ev, greatest):
    """Full color sizes and excesses for q=35, t=60 after reduction."""
    out = []
    for e, f in [(12, 13), (13, 12)]:
        if min(e-eu, f-ev) < 0:
            continue
        for na, nb in product(range(max(a, 47), 4*e+2), range(max(b, 47), 4*f+2)):
            if (na == a and eu != e) or (nb == b and ev != f):
                continue
            if greatest and ((a < na and e == eu) or (b < nb and f == ev)):
                continue
            if ((a, b) == (na, nb)) == (d == 35):
                out.append((na, nb, e, f))
    return out


@lru_cache(None)
def has_cover(profile):
    return any(covers(profile, list(blocks(profile))))


def two_rows(d):
    """Use the least triple if it misses a heavy, the greatest ordinary sets otherwise."""
    for row in sorted(set(oriented(d, 2))):
        h, a, b, k, c, x, y, u, v, r, s = row
        m = h-k
        lhs = fan(x, u, k-r)
        rhs = fan(y, v, m-s)
        for ia, ib in product(range(c-lhs+1), range(c-rhs+1)):
            eu = c-ia-3*k+2*r+eta(x)+u
            ev = c-ib-3*m+2*s+eta(y)+v
            if min(ia+ib-2, c-ia-ib, eu-eta(a), ev-eta(b),
                   a-k+r-c+ib, b-m+s-c+ia) < 0:
                continue
            sizes = colors(d, a, b, eu, ev, not r+s)
            places = attachments(d, a, b, eu, ev)
            if not sizes or not places:
                continue
            if not r+s and not has_cover((h, k, c, x, y, u, v, c-ia-ib, ia, ib)):
                continue
            for na, nb, e, f in sizes:
                if min(na-k-c, nb-m-c, e-c+ia+3*k-eta(na-k), f-c+ib+3*m-eta(nb-m)) < 0:
                    continue
                for ra, rb in product(range(min(ia, c-ib-rhs)+1), range(min(ib, c-ia-lhs)+1)):
                    ea, eb = a-k+r-c+rb, b-m+s-c+ra
                    if min(ea, eb, na-a-r-rb, nb-b-s-ra,
                           eta(x)+u-eta(c+ea), eta(y)+v-eta(c+eb)) < 0:
                        continue
                    for i, j, bu, bv in places:
                        if i > ea+ra or j > eb+rb or bu < s+ra or bv < r+rb:
                            continue
                        yield (row, (ia, ib, eu, ev), (na, nb, e, f),
                               (ra, rb, ea, eb), (i, j, bu, bv))


def gap_three(a, b, eu, ev, i, j, bu, bv):
    """Equality on adding the isolates means that all places see isolates."""
    if i and j:
        assert bu == 2*i+eta(b+i)-ev and bv == 2*j+eta(a+j)-eu
    if max(bu, bv) <= 4:
        assert i+j <= 2
        return False
    return True


def two(d, exceptions):
    counts = Counter()
    for row, aux, full, mates, places in two_rows(d):
        h, a, b, k, c, x, y, u, v, r, s = row
        ia, ib, eu, ev = aux
        na, nb, e, f = full
        ra, rb, ea, eb = mates
        i, j, bu, bv = places
        m = h-k
        assert min(ea+ra, eb+rb) <= 3
        assert all(fan(x, u, n) >= 3*n for n in range(1, k-r+1))
        triples = all(fan(y, v, n) >= 3*n for n in range(1, m-s+1))
        assert triples or ia <= 2 or ib == ea == eb == ra == rb == 0
        if r+s:
            assert d in (33, 34)
            if d == 33 and max(na-a, nb-b) <= 1 and (eu, ev) == (e, f):
                assert na-k == nb-m == c == 37
                # Full light graph has all matching edges, but edges between
                # supports of opposite colors are possible. Reserve on S.
                assert r+s == 1 and (ib <= 1 if r else ia <= 2 or ib == 0)
                assert not u+v
                assert triples
                counts["small"] += 1
            else:
                counts["omitted"] += 1
        elif d > 32:
            counts["ordinary"] += 1
        elif min(na-k-c, nb-m-c) <= 3 and (triples or ia <= 2):
            counts["direct"] += 1
        elif not gap_three(a, b, eu, ev, i, j, bu, bv):
            counts["standard"] += 1
        else:
            assert (k, m, r, s, ra, rb, eu, ev) == (10, 10, 0, 0, 0, 0, 11, 12)
            assert triples and bv >= 5 and bu <= 2 and eb == 2
            assert na-k-c <= (5 if bv == 5 else 4)
            if bv == 5:
                assert j == 2 and bv == 2*j+eta(a+j)-eu
            exceptions.add((a, b, c, i, j, bu, bv, na-k-c))
            counts["exception"] += 1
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
        possibilities = [(eu, ev, places)
                         for eu, ev in product(range(eta(a), 14), range(eta(b), 14))
                         if colors(d, a, b, eu, ev, True)
                         for places in attachments(d, a, b, eu, ev)]
        if not possibilities:
            continue
        if d == 32:
            for eu, ev, places in possibilities:
                assert not gap_three(a, b, eu, ev, *places)
        assert min(a-k-g, b-m-f) <= 3
        if not u:
            assert all(fan(x, u, n, False) >= 3*n for n in range(1, k+1))
        if not u+v:
            counts["triples"] += 1
        elif not u and c-f <= 1:
            counts["pairs"] += 1
        elif not u and c-f <= 2:
            assert all(fan(y, v, n, False) >= 2*n+1 for n in range(1, m+1))
            counts["omit"] += 1
        elif not u:
            assert a-k == c == g and v == 1 and d-h-3-eta(c) <= 1
            counts["star"] += 1
        else:
            assert x == y == a-k == c == g == 37 and u == v == 1
            assert d-h-3-eta(c) == 0
            assert all(fan(x, u, n, False) >= 3*n-1 for n in range(1, k+1))
            assert all(fan(y, v, n, False) >= 2*n+1 for n in range(1, m+1))
            counts["both"] += 1
    return counts


def check_end_lists():
    """Compare the two-path criterion with direct enumeration of acyclic joins."""
    slots = range(7)
    # Two paths supply two ends each. All other paths supply just one.
    paths = (0, 0, 1, 1, 2, 3, 4)
    lists = [mask for mask in range(1 << len(slots)) if mask.bit_count() >= 3]
    choices = {mask: [(i, j) for i, j in combinations(slots, 2)
                      if mask >> i & 1 and mask >> j & 1] for mask in lists}

    def possible(family, used=0, components=paths):
        if not family:
            return True
        for i, j in choices[family[0]]:
            pair = (1 << i) | (1 << j)
            if pair & used or components[i] == components[j]:
                continue
            merged = tuple(components[i] if p == components[j] else p for p in components)
            if possible(family[1:], used | pair, merged):
                return True
        return False

    def criterion(family):
        feasible = True
        for size in range(1, len(family)+1):
            for subset in combinations(family, size):
                union = 0
                for mask in subset:
                    union |= mask
                if union.bit_count() < 2*size+1:
                    return None
                exclusive = sum(union & pair == pair and
                                sum(bool(mask & pair) for mask in subset) == 1
                                for pair in (3, 12))
                if union.bit_count() - exclusive < 2*size:
                    feasible = False
        return feasible

    totals = Counter()
    for size in range(1, 4):
        for family in combinations_with_replacement(lists, size):
            prediction = criterion(family)
            if prediction is not None:
                assert prediction == possible(family), family
                totals[size, prediction] += 1
    assert sum(totals.values()) == 88077
    assert sum(totals[size, False] for size in range(1, 4)) == 142
    # Three paths with both ends available and a seventh slot on a fourth path.
    first_two = 0b1001111
    last = 0b1110000
    assert not possible((first_two, first_two, last), components=(0, 0, 1, 1, 2, 2, 3))
    return totals


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    expected_two = {
        32: dict(direct=905, standard=564, exception=22),
        33: dict(ordinary=1084, omitted=205, small=5),
        34: dict(ordinary=667, omitted=208),
        35: dict(ordinary=47),
    }
    expected_larger = {
        32: dict(triples=2, pairs=1),
        33: dict(triples=14),
        34: dict(triples=17, pairs=12, star=4),
        35: dict(triples=13, pairs=20, omit=3, star=2, both=3),
    }
    exceptions = set()
    for d in range(32, 36):
        small, large = two(d, exceptions), larger(d)
        assert small == expected_two[d] and large == expected_larger[d]
        print(d, small, large)
    assert exceptions == {
        (44, 46, 34, 0, 2, 0, 5, 4),
        (44, 46, 34, 0, 2, 0, 5, 5),
        (45, 46, 34, 1, 2, 2, 5, 4),
        (45, 46, 34, 1, 2, 2, 5, 5),
        (45, 47, 35, 0, 1, 0, 6, 4),
        (45, 47, 35, 0, 2, 1, 6, 4),
    }
    print("a b c i j B_U B_V unmatched_A")
    for case in sorted(exceptions):
        print(*case)
    print("Two-path criterion", check_end_lists())
