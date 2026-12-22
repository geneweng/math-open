"""Finite checks of splitting.tex. Run with Python 3, no dependencies."""
from itertools import combinations, permutations, product


def forest(edges, n):
    sets = list(range(n))
    degrees = [0] * n
    for u, v in edges:
        left, right = sets[u], sets[v]
        if left == right:
            return None
        for a in (u, v):
            degrees[a] += 1
            if degrees[a] > 2:
                return None
        sets = [left if c == right else c for c in sets]
    return degrees


def completion_test(edges, cliques, b, n):
    """Contract only degree-one contacts, as in the second fixed-edge test."""
    d = forest(edges, n)
    if d is None or any(d[i] != 2 for i in b):
        return False
    group = list(range(n))
    for clique in cliques:
        ones = [i for i in clique if d[i] == 1]
        if len(ones) % 2 or (not ones and any(d[i] == 0 for i in clique)):
            return False
        for i in ones:
            group[i] = ones[0]
    ends = {i for i in range(max(b)+1, n) if d[i] == 1}
    while True:
        more = {group[u] for a in edges for u, v in (a, a[::-1]) if group[v] in ends}
        if more <= ends:
            return all(group[u] in ends for u, v in edges)
        ends |= more


def subsets(items):
    for size in range(len(items)+1):
        yield from combinations(items, size)


def check_exterior():
    total = passed = 0
    for sizes, count_b, count_l in [((2, 2), 1, 2), ((3,), 2, 2), ((4,), 1, 2),
                                     ((1, 2), 2, 2), ((2,), 2, 3)]:
        cliques = [range(sum(sizes[:i]), sum(sizes[:i+1])) for i in range(len(sizes))]
        d = sum(sizes) + count_b
        b = range(sum(sizes), d)
        n = d + count_l
        interior = [e for f in cliques for e in combinations(f, 2)]
        exterior = [e for e in combinations(range(n), 2) if e[1] >= sum(sizes)]
        for e in subsets(exterior):
            total += 1
            actual = False
            if len(e) < n:
                for h in subsets(interior):
                    deg = forest(e+h, n)
                    if deg is not None and all(v == 2 for v in deg[:d]):
                        actual = True
                        break
            assert actual == completion_test(e, cliques, b, n), (sizes, e)
            passed += actual
    print(total, "fixed exterior selections,", passed, "completable")


def check_opening():
    cases = 0
    for n in range(2, 7):
        full = (1 << n)-1
        pairs = [e for e in combinations(range(n), 2)]
        possible = {(a,b): set() for a, b in permutations(range(n), 2)}
        for p in permutations(range(n)):
            for a,b in zip(p, p[1:]):
                possible[p[0],p[-1]].add(tuple(sorted((a,b))))
        for x in range(1, full+1):
            for y in range(1, full+1):
                if x | y != full:
                    continue
                hits = set()
                for a,b in possible:
                    if (x >> a) & (y >> b) & 1:
                        hits |= possible[a,b]
                assert len(hits) == len(pairs), (n, x, y, hits)
                cases += len(pairs)
    print(cases, "prescribed edges with covering contact sets")


def pairings(items):
    if not items:
        yield ()
        return
    for i in range(1, len(items)):
        for rest in pairings(items[1:i] + items[i+1:]):
            yield ((items[0],items[i]),) + rest


def possible_paths(n, contacts, separate=False):
    """Try actual path orders. -1 is a contact anywhere in the clique."""
    for pairs in pairings(tuple(range(len(contacts)))):
        if separate and (0, 1) in pairs:
            continue
        # A pair uses one vertex or an edge with specified ends. Once
        # one edge has been used it can absorb arbitrary remaining vertices.
        def rec(k, unused, extensible):
            if k == len(pairs):
                return not unused or extensible
            u, v = pairs[k]
            a, b = contacts[u], contacts[v]
            for i in unused if a == -1 else {a} & unused:
                for j in unused if b == -1 else {b} & unused:
                    if rec(k+1, unused-{i,j}, extensible or i != j):
                        return True
            return False
        if rec(0, set(range(n)), False):
            return True
    return False


def check_sinks():
    total = 0
    for n in range(2, 9):
        for p in range(n):
            # Contact 0 is the fixed cycle edge, free edge is number 1.
            # The p branch marks and the fixed contact are distinct.
            incoming = (0, -1) + tuple(range(1, p+1))
            for a,b in permutations(range(n), 2):
                keep = (a,b) if not p else () if p%2 == 0 else (b if p == 1 and a == 1 else a,)
                assert possible_paths(n, incoming+keep, True), (n,p,a,b)
                total += 1
    print(total, "mixed-cycle sink configurations up to relabelling")


def check_rules():
    cases = 0
    # 0: no incoming branch. 1: eligible exit. 2: p=1 blocked exit.
    # 3: p>=2. Check cyclic consistency and that a connection is dropped.
    for n in range(2, 10):
        for modes in product(range(4), repeat=n):
            if not any(modes):
                continue
            y = [int(m not in (1, 3)) for m in modes]
            if all(y):
                y[modes.index(2)] = 0
            for i,m in enumerate(modes):
                assert m != 0 or y[i]
                assert m not in (1,3) or not y[i]
                assert m != 2 or y[i-1] or y[i]
            assert not all(y)
            cases += 1
    print(cases, "cyclic sequences of local rules")


def check_stars():
    """Maximize the exact score, retaining every subset of the center.

    States track which center vertices see a selected label and whether
    a shared terminal has been reached. Each leaf is a clique of twins.
    A selected leaf and its selected labels form one component until
    attached to the center. With no leaf, the labels are independent.
    """
    for n, terminals in [(7, 26), (8, 23)]:
        full = (1 << n)-1
        contacts = [full ^ (1 << i) for i in range(n)]
        arms = [contacts[:n-6]] + [[m] for m in contacts[n-6:]] + [[full ^ 1]]*3
        local = [-10**6, -10**6]
        for center in range(full+1):
            start = 9 if center else 0
            neighbors = (full ^ center) if center else 0
            states = {(neighbors, bool(center)): start}
            for i, arm in enumerate(arms):
                nxt = {}
                for have_leaf, labels in product((False, True), range(1 << len(arm))):
                    linked = free = missed = mask = 0
                    for j, c in enumerate(arm):
                        if (labels >> j) & 1:
                            mask |= c & ~center
                            if c & center:
                                linked += 1
                            else:
                                free += 1
                        elif have_leaf or c & center:
                            missed += 1
                    if have_leaf:
                        change = 9 * (linked == 0) - 4 * (missed + 3*(i >= 7))
                    else:
                        change = 9 * free - 4 * (missed + n * bool(labels))
                    for (x, seen), value in states.items():
                        key = (x | mask, seen or (have_leaf and i < 7))
                        nxt[key] = max(nxt.get(key, -10**6), value+change)
                states = nxt
            for (x, seen), value in states.items():
                local[seen] = max(local[seen], value - 4*x.bit_count())
        best = max(sum(local[s] for s in states) - 4*terminals*any(states)
                   for states in product(range(2), repeat=3))
        assert best == 1 and local == [0, 63-4*n]
        assert 3*n+terminals == 47
        print("order", n, "local maxima", local, "global maximum", best)


def check_homes():
    """Enumerate connected incidence patterns with up to five cliques.

    For each edge its end contacts are either both complete or partial
    at just one end. Test the necessary independence restrictions on
    all subsets of edges before looking for homes.
    """
    from itertools import combinations_with_replacement
    total = exceptional = 0
    for n in range(2, 6):
        pairs = list(combinations(range(n), 2))
        for k in (n-1, n):
            for edges in combinations_with_replacement(pairs, k):
                component = {0}
                for _ in range(n):
                    for edge in edges:
                        if component.intersection(edge):
                            component.update(edge)
                if len(component) < n:
                    continue
                constraints = []
                for idx in subsets(tuple(range(k))):
                    if not idx:
                        continue
                    ends = [v for i in idx for v in edges[i]]
                    leaves = [(i, v) for i in idx for v in edges[i] if ends.count(v) == 1]
                    constraints.append((len(set(ends))-len(idx), leaves))
                choices = [(-1, u, v) for u, v in edges]
                for missed in product(*choices):
                    if any(sum(missed[i] == v for i, v in leaves) > slack
                           for slack, leaves in constraints):
                        continue
                    total += 1
                    homes = [tuple(x for x in e if x != m) for e, m in zip(edges, missed)]
                    if any(len(set(h)) == k for h in product(*homes)):
                        continue
                    exceptional += 1
                    assert n == k
                    assert any(len(set(h)) == k-1 and max(h.count(i) for i in h) == 2
                               for h in product(*homes))
                    # Locate the cycle by repeatedly discarding leaves.
                    cyc = set(range(k))
                    while True:
                        ends = [v for i in cyc for v in edges[i]]
                        remove = {i for i in cyc if any(ends.count(v)==1 for v in edges[i])}
                        if not remove:
                            break
                        cyc -= remove
                    constrained = [missed[i] for i in cyc if missed[i] != -1]
                    assert len(constrained) == 2 and len(set(constrained)) == 1
    print(total, "connected home patterns,", exceptional, "requiring a double home")


def check_extra():
    """Branching flow with extra copies, modulo renaming clique vertices.

    A state counts unused, singly used and doubly used vertices. Enumerate
    all ways an allowed contact set can meet these classes and apply the
    preference for a fresh vertex. All counts refer to the state before
    inserting unused labels.
    """
    cases = 0
    for n in (5, 6, 7):
        f = 8-n
        for fixed, extra, home in product(range(n+1), range(f+1), range(2)):
            r = fixed+extra+home
            if r < 2:
                continue
            for dup in range(1+int(fixed > 0 and r % 2)):
                singles = fixed + r%2 - 2*dup
                if singles+dup > n:
                    continue
                states = {(n-singles-dup, singles, dup)}
                for need in [f+2]*extra + [n]*home:
                    nxt = set()
                    for empty, one, two in states:
                        for a,b,c in product(range(empty+1), range(one+1), range(two+1)):
                            if a+b+c < need:
                                continue
                            if a:
                                nxt.add((empty-1, one+1, two))
                            else:
                                assert b
                                nxt.add((empty, one-1, two+1))
                    states = nxt
                assert states
                for empty, one, two in states:
                    assert one % 2 == 0 and (one or not empty)
                    assert two+one//2+1-home <= n
                    cases += 1
    print(cases, "terminal states of the repeated-contact rule")


def check_ownership():
    """Two exit slots per component. An extra slot can coincide with
    either possible exit of one component or neither. Extras are distinct.
    """
    count = 0
    for n in range(1, 6):
        # Missing transitions into a matching exit are all equivalent.
        for target in product(range(-1, 2*n), repeat=n):
            hits = [i for i in target if i >= 0]
            if len(hits) != len(set(hits)):
                continue
            choice = [2*i for i in range(n)]
            done = set()
            for i in range(n):
                chain = set()
                while i >= 0 and i not in done and i not in chain:
                    chain.add(i)
                    predecessor, i = i, target[i]//2
                if i in chain:
                    choice[i] = 2*i + 1 - target[predecessor]%2
                done |= chain
            # Test the resulting paths as edges on the terminal set,
            # giving every unmatched extra its own fresh endpoint.
            edges = [(choice[i], t if t >= 0 else 2*n+i) for i,t in enumerate(target)]
            assert forest(edges, 3*n) is not None, (target, choice)
            count += 1
    print(count, "patterns of coincident terminals for two openings")


def check_four():
    """Enumerate fixed contacts up to symmetry and all four-element lists.

    Test an unused label by adding its two ends as a distinguished pair of
    incidences that must lie in different visits before concatenating at the
    label. All other contacts are singly used except at most one repetition.
    """
    total = 0
    for n in range(4, 9):
        for m in range(2, n+2, 2):
            for dup in (0, 1):
                if m-dup > n or (dup and m == 2):
                    continue
                fixed = tuple(range(m-dup)) + (0,)*dup
                for allowed in combinations(range(n), 4):
                    assert any(possible_paths(n, choices+fixed, True)
                               for choices in combinations(allowed, 2)), (n, fixed, allowed)
                    total += 1
        for m in range(1, n+2, 2):
            for dup in (0, 1):
                if m-dup > n or (dup and m == 1):
                    continue
                fixed = tuple(range(m-dup)) + (0,)*dup
                for allowed in combinations(range(n), 4):
                    assert any(possible_paths(n, (x,)+fixed) for x in allowed), (n, fixed, allowed)
                    total += 1
    print(total, "four-neighbor insertion and retention cases")


def check_determinant():
    """Direct choices vs. a signed determinant over squarefree polynomials."""
    cases = 0
    for n, extra in ((2, 2), (3, 1), (4, 0)):
        options = []
        for i in range(n):
            others = [x for x in range(n+extra) if x != i]
            options.append([s for s in subsets(others) if s])
        for rows in product(*options):
            direct = 0
            for chosen in product(*rows):
                if len(set(chosen)) != n:
                    continue
                # An arc goes to the home of its single contact. The
                # extra variables represent contacts in unindexed cliques.
                reach = {x for x in range(n, n+extra)}
                for _ in range(n):
                    reach |= {i for i, x in enumerate(chosen) if x in reach}
                direct += all(i in reach for i in range(n))
            signed = 0
            for perm in permutations(range(n)):
                sets = [rows[i] if i == j else (j,) if j in rows[i] else ()
                        for i,j in enumerate(perm)]
                if not all(sets):
                    continue
                inversions = sum(a > b for i,a in enumerate(perm) for b in perm[i+1:])
                negatives = sum(i != j for i,j in enumerate(perm))
                signed += (-1)**(inversions+negatives) * sum(
                    len(set(v)) == n for v in product(*sets))
            assert direct == signed, (rows, direct, signed)
            cases += 1
    print(cases, "squarefree determinant comparisons")


if __name__ == "__main__":
    check_determinant()
    check_four()
    check_ownership()
    check_extra()
    check_stars()
    check_homes()
    check_opening()
    check_sinks()
    check_rules()
    check_exterior()
