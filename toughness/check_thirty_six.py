"""Necessary inequalities in thirty_six.tex. Run python3 toughness/check_thirty_six.py."""

from collections import Counter
from itertools import combinations, product

from check_sixty import attachments, has_cover
from check_thirty_two import oriented
from check_twenty_three import eta, fan, lower


def sizes(d, a, b, eu, ev, r, s, q):
    """The excesses of the full colors are both twelve."""
    if max(eu, ev) > 12:
        return
    for na, nb in product(range(max(a+r, lower(q)), 50), range(max(b+s, lower(q)), 50)):
        if (a == na and eu != 12) or (b == nb and ev != 12):
            continue
        if not r+s and ((a < na and eu == 12) or (b < nb and ev == 12)):
            continue
        if ((a, b) == (na, nb)) == (d == q):
            yield na, nb


def two_rows(d, q=36):
    """The mate, block, and slack tests of sixty.tex, Section 3."""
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
            full = list(sizes(d, a, b, eu, ev, r, s, q))
            places = attachments(d, a, b, eu, ev)
            if not full or not places:
                continue
            if not r+s and not has_cover((h, k, c, x, y, u, v, c-ia-ib, ia, ib)):
                continue
            for na, nb in full:
                if min(na-k-c, nb-m-c, 12-c+ia+3*k-eta(na-k), 12-c+ib+3*m-eta(nb-m)) < 0:
                    continue
                for ra, rb in product(range(min(ia, c-ib-rhs)+1), range(min(ib, c-ia-lhs)+1)):
                    ea, eb = a-k+r-c+rb, b-m+s-c+ra
                    if min(ea, eb, na-a-r-rb, nb-b-s-ra,
                           eta(x)+u-eta(c+ea), eta(y)+v-eta(c+eb)) < 0:
                        continue
                    for i, j, bu, bv in places:
                        if i > ea+ra or j > eb+rb or bu < s+ra or bv < r+rb:
                            continue
                        yield row, (ia, ib, eu, ev), (na, nb), (ra, rb, ea, eb), (i, j, bu, bv)


def two(d, q=36):
    counts = Counter()
    exceptional = set()
    for row, aux, full, mates, places in two_rows(d, q):
        h, a, b, k, c, x, y, u, v, r, s = row
        ia, ib, eu, ev = aux
        na, nb = full
        ra, rb, ea, eb = mates
        i, j, bu, bv = places
        m = h-k
        left = not r and all(fan(x, u, n) >= 3*n for n in range(1, k+1))
        right = not s and all(fan(y, v, n) >= 3*n for n in range(1, m+1))
        if min(na-k-c, nb-m-c) <= 3:
            assert (left and right) or (left and ia <= 2) or (right and ib <= 2)
            counts["full"] += 1
            continue
        assert left and right and not ra+rb and min(ea, eb) <= 3
        if q-d <= 3:
            assert q-d in (2, 3)
            assert i+j <= 1 and max(bu, bv) <= 4
            counts["extension"] += 1
        elif (i, j) == (ea, eb):
            counts["owners"] += 1
        else:
            assert (k, m, c, ia, ib, eu, ev, i, j) == (10, 10, 34, 2, 2, 11, 11, 0, 0)
            assert (a, b, ea, eb, bu, bv) in ((44, 45, 0, 1, 0, 3), (45, 45, 1, 1, 2, 2),
                                               (45, 45, 1, 1, 1, 1))
            assert bu+bv == a+b-2*d-22
            assert 3 <= nb-b <= 4 and na-a <= 5
            assert na-k-c <= 5 and nb-m-c <= 5
            exceptional.add((a, na, nb))
            counts["groups"] += 1
    if q-d >= 4:
        assert exceptional == set(product((44, 45) if d == 32 else (45,),
                                           range(lower(q), 50), range(lower(q), 50)))
        assert len(exceptional) == counts["groups"]
    return counts


def larger(d, q=36):
    counts = Counter()
    for row in sorted(set(oriented(d, 3))):
        h, a, b, k, c, x, y, u, v, r, s = row
        m = h-k
        f, g = fan(x, u, k-r, False), fan(y, v, m-s, False)
        if f > b-m+s or g > a-k+r:
            continue
        options = [(i, j, bu, bv)
                   for eu, ev in product(range(eta(a), 13), range(eta(b), 13))
                   if list(sizes(d, a, b, eu, ev, r, s, q))
                   for i, j, bu, bv in attachments(d, a, b, eu, ev)
                   if bu >= s and bv >= r]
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
            assert d == 36 and c == g == 37 and v == 1 and d-h-3-eta(c) <= 1
            assert not r+s and a-k in (37, 38)
            if u:
                assert u == 1 and x == 37 and a-k == 37
                assert all(eta(x+n) >= eta(x)+1 for n in range(1, k+1))
            if a-k == 38:
                assert c-f <= 2
            counts["all_A"] += 1
        assert d in (32, 34, 35, q)
        if d == 32:
            assert not r+s and not u
            for i, j, bu, bv in options:
                assert bu == 0 and b-m-j == f
        if d == 34:
            assert all(bu == bv == 0 for i, j, bu, bv in options)
        if d == 35:
            assert not u+r and c-f <= 1 and 49-k-g <= 3
    return counts


def check_unmatched():
    """Each template is a supergraph on 5+5 vertices. Lower case denotes A."""
    # a,A are the two contacts. b,B are unmatched vertices in W.
    # x,X are roots. p,P are the first loop. r,R and s,S are extra pairs.
    # In I only B is present. In II both b and B are present.
    cases = [
        ("I, two loops", "axprl", "APRLB", "pP rR xB lL lB", ""),
        ("II, two loops", "axbpr", "AXBPR", "pP rR xB bX bB", ""),
        ("I, three pairs", "axprs", "APRSB", "pP rR sS xB rS", ""),
        ("II, nonroot sink", "axbpy", "AXBPY", "pP xB bX bB bY", ""),
        ("II, four roots", "axbpy", "AXBPY", "pP xB bX bB yB bY", "xA yA aX aY"),
    ]

    def disjoint_cycles(left, right, edges):
        # Every pair of disjoint bipartite cycles on ten vertices contains a square.
        for pair, other in product(combinations(left, 2), combinations(right, 2)):
            if not all(x+y in edges for x in pair for y in other):
                continue
            vertices = set(left+right).difference(pair, other)
            remaining = [e for e in edges if set(e) <= vertices]
            while vertices:
                degree = Counter("".join(remaining))
                leaf = next((v for v in vertices if degree[v] < 2), None)
                if leaf is None:
                    return True
                vertices.remove(leaf)
                remaining = [e for e in remaining if leaf not in e]
        return False

    count = 0
    for name, left, right, internal, required in cases:
        edges = set(internal.split()) | {x+"A" for x in left} | {"a"+y for y in right}
        assert len(set(left)) == len(set(right)) == 5
        assert all(x in left and y in right for x, y in edges)
        assert disjoint_cycles(left, right, edges) == bool(required), name
        count += 1
        for edge in required.split():
            assert not disjoint_cycles(left, right, edges-{edge}), (name, edge)
            count += 1
    return count


def check_paths():
    """All incoming paths at the four roots, including paths joining two roots."""
    def entries(roots):
        if not roots:
            yield []
            return
        x, rest = roots[0], roots[1:]
        for paths in entries(rest):
            yield paths
            yield [(x, "end"+x)] + paths
        for i, y in enumerate(rest):
            for paths in entries(rest[:i]+rest[i+1:]):
                yield [(x, y)] + paths

    def edges(path):
        return {frozenset((x, y)) for x, y in zip(path, path[1:])}

    allowed = edges("vpqu") | edges("zv") | edges("uw")
    for x, y, f, g in ("xyfg", "XYFG"):
        allowed |= edges((x, f, y, g, x)) | edges(("v", x)) | edges(("u", y))
    count = 0
    for paths in entries("xyXY"):
        entered = set().union(*paths)
        base = {frozenset(path) for path in paths}
        chosen = edges("vpqu")
        for x, y, f, g, contact, end in ("xyfgvz", "XYFGuw"):
            if x in entered or y in entered:
                chosen |= edges((contact, end))
                if x in entered and y in entered:
                    chosen |= edges((x, f)) | edges((y, g))
                elif x in entered:
                    chosen |= edges((x, g, y, f))
                else:
                    chosen |= edges((y, g, x, f))
            else:
                first, second = (x, y) if contact == "v" else (y, x)
                chosen |= edges((contact, first, g, second, f))
        assert chosen <= allowed and not base & chosen
        degree = Counter(v for edge in base | chosen for v in edge)
        assert all(degree[v] == 2 for v in "xyXYpquv") and max(degree.values()) == 2
        component = {v: v for v in degree}
        for a, b in base | chosen:
            i, j = component[a], component[b]
            assert i != j, paths
            component = {v: i if old == j else old for v, old in component.items()}
        count += 1
    return count


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    assert (lower(36), lower(37)) == (48, 49) and eta(48) == eta(49) == 12
    assert 37+2*eta(lower(37)) == 61
    for q, totals in [(36, (122, 18)), (37, (30, 9))]:
        small, big = 0, 0
        for d in range(32, q+1):
            rows, tuples = two(d, q), larger(d, q)
            small += sum(rows.values())
            big += sum(tuples.values())
            print(q, d, dict(rows), dict(tuples))
        assert (small, big) == totals
    graphs, patterns = check_unmatched(), check_paths()
    assert (graphs, patterns) == (9, 43)
    print(graphs, "unmatched graphs and", patterns, "entry patterns verified")
