"""Finite checks for Simultaneous terminal reassignment in the 9/4 conjecture."""
from collections import Counter
from itertools import combinations, combinations_with_replacement, product


def subsets(items):
    seq = sorted(items)
    for count in range(len(seq) + 1):
        for part in combinations(seq, count):
            yield frozenset(part)


def edge(u, v):
    assert u != v
    return min(u, v), max(u, v)


def adjacency(n, edges):
    result = [set() for _ in range(n)]
    for u, v in edges:
        result[u].add(v)
        result[v].add(u)
    return result


def component(adj, v):
    stack = [v]
    seen = {v}
    while stack:
        for w in adj[stack.pop()] - seen:
            stack.append(w)
            seen.add(w)
    return seen


def valid(n, edges, constrained):
    # Independent cycle check by component edge counts.
    adj = adjacency(n, edges)
    if any(len(row) > 2 for row in adj):
        return False
    if any(len(adj[x]) != 2 for x in constrained):
        return False
    unseen = set(range(n))
    while unseen:
        path = component(adj, next(iter(unseen)))
        if sum(len(adj[x]) for x in path) != 2 * len(path) - 2:
            return False
        unseen -= path
    return True


def receivers(adj, group):
    return set().union(*(adj[x] for x in group))


def choices(adj, outside, banned):
    order = sorted(outside)
    options = [list(combinations(sorted(adj[x] - banned), 2)) for x in order]
    for selected in product(*options):
        if len(set().union(*selected)) == 2 * len(order):
            yield dict(zip(order, selected))


def repair(adj, D, X, seed, chosen, stats):
    n = len(adj)
    O = D - X
    U = O & receivers(adj, X)
    I = X - receivers(adj, X)
    incoming = {u: I.intersection(chosen[u]) for u in U}
    edges = set(seed)
    protected = set()
    released = set()
    while True:
        current = adjacency(n, edges)
        u = next((u for u in sorted(U) if len(current[u]) < len(incoming[u])), None)
        if u is None:
            break
        i = min(incoming[u] - current[u])
        if u in released:
            stats["cascaded steps"] += 1
        if i in component(current, u):
            stats["cuts on same path"] += 1
        for z in sorted(current[i]):
            trial = edges - {edge(i, z)}
            if u not in component(adjacency(n, trial), i):
                break
        else:
            raise AssertionError("no legal cut")
        assert edge(i, z) not in protected and z not in X
        released.add(z)
        edges = trial | {edge(i, u)}
        protected.add(edge(i, u))
        stats["protected edges"] += 1
        assert valid(n, edges, X)
        assert len(protected) <= sum(map(len, incoming.values()))
    # Delete one outgoing arc of each directed cycle. Track incoming
    # arcs separately so that the two copies of a mutual edge stay distinct.
    current = adjacency(n, edges)
    children = {x: sorted(set(chosen[x]) - X) for x in O}
    for u in U:
        need = 2 - len(current[u])
        assert need <= len(children[u])
        children[u] = children[u][:need]
    parent = {y: x for x, row in children.items() for y in row}
    done = set()
    for v in sorted(O):
        trace = []
        x = v
        while x in parent and x not in done and x not in trace:
            trace.append(x)
            x = parent[x]
        if x in trace:
            cycle = trace[trace.index(x):]
            stats[f"cycle of order {len(cycle)}"] += 1
            skip = (parent[x], x)
            for y in cycle:
                for z in children[y]:
                    if z in cycle and (y, z) != skip:
                        edges.add(edge(y, z))
        done.update(trace)
    # Process vertices whose parent has already made its decision.
    cyclic = set()
    for x in O:
        if x in parent and edge(x, parent[x]) in edges:
            cyclic.update((x, parent[x]))
    pending = set(O)
    while pending:
        x = min(x for x in pending if x not in parent or parent[x] not in pending
                or x in cyclic)
        pending.remove(x)
        free = 2 - len(adjacency(n, edges)[x])
        options = [z for z in children[x] if z not in cyclic]
        assert 0 <= free <= len(options)
        edges.update(edge(x, z) for z in options[:free])
    assert valid(n, edges, D)
    assert all(v in adj[u] for u, v in edges)
    assert all(i in I or j in I for i, j in seed - edges)
    stats["extensions"] += 1


def test_extension(n, k, stats):
    D = frozenset(range(k))
    allowed = [(i, j) for i, j in combinations(range(n), 2) if i in D]
    for G in subsets(allowed):
        stats["graphs"] += 1
        adj = adjacency(n, G)
        groups = list(subsets(D))
        deficiency = {X: 2 * len(X) - len(receivers(adj, X)) for X in groups}
        q = max(deficiency.values())
        for X, score in deficiency.items():
            if score != q or X == D:
                continue
            plans = list(choices(adj, D - X, receivers(adj, X)))
            assert plans
            allowed_here = [e for e in G if X.intersection(e)]
            for seed in subsets(allowed_here):
                if not valid(n, seed, X):
                    continue
                for plan in plans:
                    repair(adj, D, X, seed, plan, stats)


def test_cascade(p):
    # Each cut releases the next sender. The final two paths share
    # a terminal so that X has exactly twice its size in receivers.
    D = frozenset(range(2*p))
    X = frozenset(range(p, 2*p))
    seed = set()
    plan = {}
    for j in range(p):
        left = j + 1 if j + 1 < p else 3*p - 2
        seed.update((edge(p+j, left), edge(p+j, 2*p+j)))
        plan[j] = (p+j, 3*p+j)
    graph = seed | {edge(u, v) for u, row in plan.items() for v in row}
    adj = adjacency(4*p, graph)
    assert valid(4*p, seed, X)
    # X and its complement both have disjoint pairs of receivers.
    assert receivers(adj, X) == set(range(p)) | set(range(2*p, 3*p))
    assert all({j, 2*p+j} <= adj[p+j] for j in range(p))
    stats = Counter()
    repair(adj, D, X, seed, plan, stats)
    assert stats["cascaded steps"] == p-1 and stats["protected edges"] == p


def test_merge():
    # Enumerate all terminal lists on the path, including internal
    # vertices. Test the cuts with the path present before compression.
    patterns = lifts = inequalities = 0
    for n, m in ((2, 2), (2, 3), (4, 3)):
        C = frozenset(range(n))
        T = frozenset(range(n, n + m))
        path = {edge(i, i+1) for i in range(n - 1)}
        for contact in subsets(product(C, T)):
            adj = adjacency(n+m, path | contact)
            if not T <= receivers(adj, C):
                continue
            profiles = []
            for Y in subsets(C):
                comps = sum(v-1 not in Y for v in Y)
                gamma = receivers(adj, Y)
                if len(gamma - Y) < 2*comps + (comps+2)//4:
                    break
                profiles.append((Y, comps, gamma))
            else:
                patterns += 1
                left, right = adj[0] & T, adj[n-1] & T
                available = T if m == 3 else set()
                for ends in (left, right):
                    if len(ends) == 1:
                        available = available - ends
                # U outside C has j components, and sees exactly W of T.
                # Check the best cut and deficiency from U plus any Y.
                for W in subsets(T):
                    loss = len(W) - bool(W & available)
                    assert max(2*len(Y) - len(gamma - W)
                               for Y, _, gamma in profiles) >= loss
                    for j in range(1, 5):  # remaining j follow by periodicity
                        assert max(2*c + (j+c+2)//4 - len(gamma - W - Y)
                                   for Y, c, gamma in profiles) >= (j+2)//4 + loss
                        inequalities += 1
                for deg in range(3):
                    for used in product(available, repeat=deg):
                        assert any(a != b and used.count(a) < 2 and used.count(b) < 2
                                   and (a not in used or b not in used)
                                   for a in left for b in right)
                        lifts += 1
    print("Path compression:", patterns, "patterns,", inequalities,
          "cut tests and", lifts, "lifts")


def test_release():
    # Sinks 0,1 see terminals 2,3. Either one or both receive
    # entries from outside. Terminals 4 and 5 below are outside ends.
    # The triangle 6,7,8 enters at terminal 2 after a cut.
    tested = 0
    cycle = {edge(x, t) for x in (0, 1) for t in (2, 3)}
    for entries in ((0,), (1,), (0, 1)):
        for joined in (False, True):
            for contact in (6, 7):
                forest = cycle | {edge(6, 7), edge(8, 13-contact), edge(2, contact)}
                for index, x in enumerate(entries):
                    forest.remove(edge(x, 2+index))
                    forest.add(edge(x, 4+index))
                if joined:
                    forest.add(edge(4, 5))
                assert valid(9, forest, {0, 1, 6, 7})
                tested += 1
    print("Terminal release:", tested, "configurations")


def test_triangles():
    # Pair i is (2i, 2i+1), t_i is 6+i, extras are 9,10 and x,y are 11,12.
    count = 0
    for a, b in product(range(6), repeat=2):
        for degree in range(3):
            for old in combinations_with_replacement(range(6, 13), degree):
                edges = {edge(v, 13+i) for i, v in enumerate(old)}
                edges.update((2*i, 2*i+1) for i in range(3))
                open_pairs = list(range(3))
                places = [11]*(2-old.count(11)) + [12]*(2-old.count(12))
                if len(places) == 4:
                    i = next((i for i in open_pairs if old.count(6+i) == 2), 0)
                    open_pairs.remove(i)
                    edges.update([(2*i, 12), (2*i+1, 11)])
                    places = [11, 12]
                elif len(places) == 2:
                    i = a//2
                    open_pairs.remove(i)
                    edges.update([(a, 9), (a ^ 1, 6+i)])
                assert len(open_pairs) == len(places)
                for i, v in zip(open_pairs, places):
                    u = 2*i + int(v == 11)
                    edges.update([(u, v), (u ^ 1, 6+i)])
                assert valid(15, edges, set(range(6)) | {11, 12})
                assert all(i == a for i, j in edges if j == 9 and i < 6)
                assert all(i == b for i, j in edges if j == 10 and i < 6)
                count += 1
    assert count == 1296
    print("Three-triangle restorations:", count)


def test_one_leaf():
    # 0..2 own; 3,4 extra; 5=x,6=y. Pair 0 misses x.
    pairs = 0
    for u,v in product(range(6),repeat=2):
        for neighbor in [None, 1, 2]:
            rows = [{i//2, 6} if i%2==0 else {i//2,5} for i in range(6)]
            rows[1].remove(5)
            if neighbor is not None: rows[1].add(neighbor)
            rows[u].add(3)
            rows[v].add(4)
            skip = {0,6} if len(rows[0]|rows[1])==2 else {0} if len(rows[1])==1 else set()
            for d in range(3):
                for old in combinations_with_replacement(sorted(set(range(7))-skip),d):
                    for selected in product(*rows):
                        edges = [(selected[i],7+i) for i in range(6)]
                        edges.extend((7+i,8+i) for i in (0,2,4))
                        edges.extend((i,13+j) for j,i in enumerate(old))
                        if valid(15,edges,set(range(5,13))): break
                    else: raise AssertionError((rows,old))
                    pairs += 1
    print("One missing contact:", pairs, "restorations")


def test_mixed():
    # Shortage with a mixed group and two triangles. Use 0,1 as
    # predecessors, 2,3 and 4,5 as the pairs, 6,7 as their terminals.
    # The sinks are 8,9. The longer path also uses 10,11.
    count = 0
    for square, swap, joined in product(range(2), repeat=3):
        terminals = range(12, 14+square)
        lists = list(combinations(terminals, 2))
        for first, last in product(lists, repeat=2):
            for u, v in product(first, last):
                if u == v:
                    continue
                path = [u, 8, 10, 11, 9, v] if square else [u, 8, 9, v]
                edges = {edge(i, j) for i, j in zip(path, path[1:])}
                edges.update([(0, 1)] if joined else [(0, 15), (1, 16)])
                for i in range(2):
                    a = 2 + 2*(i ^ swap)
                    edges.update([edge(i, a+i), edge(a, a+1), edge(a+1-i, 6+(i ^ swap))])
                assert valid(17, edges, set(range(6)) | set(path[1:-1]))
                count += 1
    print("Edge and square replacements:", count)

    # Two mixed groups. The first is replaced by 4-2-3-5,
    # and 1 may still have a nonrequired leaf entering it at 3.
    # The second has sinks 6,7 and terminals 8,9, with 1->7 required.
    # 0 always enters the triangle 10,11,12.
    count = 0
    for old, other, joined in product(range(2), repeat=3):
        if joined and (old or other):
            continue
        edges = {(0, 10), (10, 11), (11, 12), (2, 4), (2, 3), (1, 7), (7, 8), (6, 9)}
        edges.add((1, 3) if old else (3, 5))
        edges.add((0, 6) if other else (6, 8))
        if joined:
            edges.add((0, 1))
        else:
            if not other:
                edges.add((0, 13))
            if not old:
                edges.add((1, 14))
        assert valid(15, edges, {0, 1, 2, 3, 6, 7, 10, 11})
        count += 1
    print("Two mixed groups with optional entries:", count)


def test_arrows():
    # A head has at most one possible tail. A tail with just one
    # possible head must be using an original request (no in-arrow).
    cases = switches = 0
    lengths = Counter()
    for n in range(1, 7):
        for owner in product(*[[-1] + [u for u in range(n) if u != v]
                               for v in range(n)]):
            heads = [[v for v, p in enumerate(owner) if p == u] for u in range(n)]
            if any(len(row) > 2 or (len(row) == 1 and owner[u] >= 0)
                   for u, row in enumerate(heads)):
                continue
            for choices in product(*(row or [-1] for row in heads)):
                cases += 1
                arrows = dict((p, w) for p, w in enumerate(choices) if w >= 0)
                def cycles():
                    result = set()
                    for start in arrows:
                        path = []
                        x = start
                        while x in arrows and x not in path:
                            path.append(x)
                            x = arrows[x]
                        if x in path:
                            result.add(frozenset(path[path.index(x):]))
                    return result
                before = cycles()
                while before:
                    cycle = min(before, key=min)
                    p = min(cycle)
                    alt, = set(heads[p]) - {arrows[p]}
                    assert alt not in arrows.values()
                    arrows[p] = alt
                    assert cycles() == before - {cycle}
                    lengths[len(cycle)] += 1
                    switches += 1
                    before.remove(cycle)
                graph = {edge(i, j) for i, j in arrows.items()}
                assert len(graph) == len(arrows) and valid(n, graph, set())
    print("Arrow configurations:", cases, "switches:", switches, dict(lengths))


def test_two_groups():
    # Contacts 0,1 are the triangle terminals and 4 is the common
    # neighbor w. Relabel a pair so its first end always sees w.
    H = frozenset(range(5))
    profiles = lifts = 0
    masks = list(subsets(H))
    for internal in (False, True):
        def pair(t):
            for x, y in product(masks, repeat=2):
                if t not in x & y or 4 not in x:
                    continue
                if 4 in y and (internal or sorted(x) > sorted(y)):
                    continue
                yield x, y
        for (a, b), (c, d) in product(pair(0), pair(1)):
            if a | b | c | d != H:
                continue
            # All nonempty one-component sets have at least two
            # neighbors. Test each choice of two components.
            first = [(a, 1), (b, 1), (a | b, 0)]
            last = [(c, 1), (d, 1), (c | d, 0)]
            if any(len(x | y) + i + j < 5
                   for (x, i), (y, j) in product(first, last)):
                continue
            profiles += 1
            omitted = set().union(*(s for s in (a, b, c, d) if len(s) == 1))
            for s in (a | b, c | d):
                if len(s) == 2:
                    omitted.update(s)
            # In each component selecting k vertices costs 2-k
            # internal neighbors. Hence the cut gain (ignoring
            # eta) and deficiency gain are both k minus new contacts.
            for seen in subsets(omitted):
                if seen:
                    assert any(2 - i - len(x - seen) >= len(seen)
                               for x, i in first + last)
            possible = set()
            for i, j, k, h in product(a, b, c, d):
                if i != j and k != h and {i, j} != {k, h}:
                    counts = tuple((i, j, k, h).count(v) for v in range(5))
                    possible.add(counts)
            for r in range(3):
                for old in combinations_with_replacement(sorted(H - omitted), r):
                    cap = tuple(2 - old.count(v) for v in range(5))
                    assert any((not internal or row[4] == cap[4]) and
                               all(x <= y for x, y in zip(row, cap))
                               for row in possible)
                    lifts += 1
    print("Two triangles:", profiles, "list patterns,", lifts, "restorations")


def test_four():
    # a=4, b=5. For the short-list reduction b has one surviving
    # edge. If not at z, it can already be on one path meeting z.
    R = frozenset(range(4))
    patterns = lifts = 0
    for P, Q in product(subsets(R), repeat=2):
        if len(P) > len(Q) or not P & Q or P | Q != R:
            continue
        patterns += 1
        for seen in subsets(R):
            if len(P) >= 3:
                after = R
            else:
                after = (R - P) | {6} | ({7} if len(P) == 2 else set())
                loss = len(seen & P) - int(len(P) == 2 and bool(seen & P))
                assert loss == int(P <= seen)
                if loss:
                    assert 2 - len((P | {5}) - seen) >= loss
            assert len(after) == len(R)
        if len(P) >= 3:
            for s, t in combinations(sorted(R), 2):
                assert (s in P and t in Q) or (t in P and s in Q)
                lifts += 1
            continue
        # b uses z, possibly joined to one outside contact 6.
        if len(P) == 2:
            for v in [None] + sorted(P):
                t = min(P & Q)
                u, = P - {t}
                edges = {(t, 5), (4, 5), (u, 4)}
                if v is not None:
                    edges.add((v, 6))
                assert valid(7, edges, {4, 5})
                lifts += 1
        for t in Q - P:
            for m in range(3 if len(P) == 2 else 1):
                for old in product(sorted(P), repeat=m):
                    for joined in range(-1, m):
                        edges = {(t, 5)} | {(v, 6+i) for i, v in enumerate(old)}
                        if joined >= 0:
                            edges.add((t, 6+joined))
                        assert any(valid(8, edges | {(4, 5), (r, 4)}, {4, 5})
                                   for r in P)
                        lifts += 1
    print("Four terminals:", patterns, "list patterns,", lifts, "restorations")


def test_bounds():
    # Independent arithmetic check of the two color and isolate cuts.
    def eta(n):
        return (n + 2) // 4

    rows = set()
    for shared in range(4, 10):
        for q in range(4, shared + 1):
            for ea in range(shared - q + 1):
                eb = shared - q - ea
                for a in range(4 * ea + 2):
                    for b in range(4 * eb + 2):
                        for m, n in product(range(a + 1), range(b + 1)):
                            if m > n:
                                continue
                            ua, ub = 2*a + ea - n - shared, 2*b + eb - m - shared
                            if min(ua, ub) < 0:
                                continue
                            i = a + b - m - n
                            if ua + eb < 2*(a-m) + eta(n+i):
                                continue
                            if ub + ea < 2*(b-n) + eta(m+i):
                                continue
                            assert m >= q + eta(n+i)
                            if m == 5:
                                assert (n, i, shared, q) == (5, 0, 6, 4)
                            else:
                                assert m >= 6 and shared >= q + 4
                            assert ea + eb - eta(a) - eta(b) <= 5 - q
                            if q == 5:
                                assert shared == 9 and ea == eb == 2
                                assert 7 <= m <= a <= 9 and 7 <= n <= b <= 9
                            rows.add((shared, q, a, b, m, n, ea, eb))
    assert {(t, q) for t, q, *_ in rows} == {(6, 4), (8, 4), (9, 4), (9, 5)}
    print("Color and isolate inequalities:", len(rows), "surviving cases")


if __name__ == "__main__":
    counts = Counter()
    for n in range(1, 6):
        for k in range(1, n + 1):
            test_extension(n, k, counts)
    test_extension(6, 3, counts)
    print(counts)
    for p in range(2, 33):
        test_cascade(p)
    print("Reassignment chains of lengths 2 through 32 passed.")
    test_merge()
    test_release()
    test_triangles()
    test_one_leaf()
    test_mixed()
    test_arrows()
    test_bounds()
    test_two_groups()
    test_four()
