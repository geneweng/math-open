"""Enumerate path segments to check the parity and attachment steps of uncontact.tex.

The checks reconstruct undirected forests and walk their components. They do
not assume the cut inequality or attempt to verify the global search counts.
"""
from collections import Counter
from itertools import pairwise

counts = Counter()


def vertex(i, side):
    return f"{side}{i}"


def path(start, n, offset, left=False, right=False):
    other = "B" if start == "A" else "A"
    seq = [vertex(offset+i, [start, other][i % 2]) for i in range(n)]
    return ([f"L{offset}"] if left else []) + seq + ([f"R{offset}"] if right else [])


def constrained(v):
    return v[0] in "AB"


def edge(a, b):
    return tuple(sorted((a, b)))


def verify(parts, delete, add, missing, odd, label):
    vertices = [v for p in parts for v in p]
    assert len(set(vertices)) == len(vertices)
    edges = {edge(a, b) for p in parts for a, b in pairwise(p)}
    for a, b in delete:
        edges.remove(edge(a, b))
    for a, b in add:
        assert a != b and edge(a, b) not in edges
        edges.add(edge(a, b))
    adj = {u: [] for u in vertices}
    for a, b in edges:
        if constrained(a) and constrained(b):
            assert a[0] != b[0]
        adj[a].append(b)
        adj[b].append(a)
    deficits = Counter(missing)
    assert set(deficits).issubset(adj)
    for u, row in adj.items():
        if constrained(u):
            assert len(row) == 2 - deficits[u], (label, u, row)
        else:
            assert len(row) <= 1
    seen = set()
    found = []
    for v in vertices:
        if v in seen or len(adj[v]) > 1:
            continue
        u, previous = v, None
        types = []
        while u is not None:
            assert u not in seen
            seen.add(u)
            if constrained(u):
                types.append(u[0])
            following = [w for w in adj[u] if w != previous]
            previous, u = u, next(iter(following), None)
        if len(types) % 2:
            assert types[0] == types[-1]
            found.append(types[0])
    assert seen == set(vertices), (label, "cycle")
    assert sorted(found) == sorted(odd), (label, found, odd)
    counts[label] += 1


def opening(limit):
    for m in range(2, limit+1, 2):
        for n in range(2, limit+1, 2):
            p = path("B", m, 0)
            r = path("B", n, 100, True, True)
            for j in range(1, n, 2):
                verify([p, r], [(r[j], r[j+1])], [(p[-1], r[j])],
                       {p[0], r[j+1]}, "AB", "even to odd")
    for m in range(1, limit+1, 2):
        for n in range(1, limit+1, 2):
            p = path("A", m, 0, right=True)
            q = path("B", n, 100, right=True)
            for j in range(2, n, 2):
                verify([p, q], [(q[j-1], q[j])], [(p[0], q[j])],
                       {q[0], q[j-1]}, "", "odd to even")
            for h in range(2, limit+1, 2):
                r = path("B", h, 200, True, True)
                for j in range(1, h, 2):
                    verify([p, q, r], [(r[j], r[j+1])], [(p[0], r[j])],
                           {q[0], r[j+1]}, "AB", "odd to odd")


def reverse(limit):
    t = "A999"
    for n in range(2, limit+1, 2):
        p = path("B", n, 0, right=True)
        for j in range(1, n-1, 2):
            verify([p, [t]], [(p[j], p[j+1])], [(p[0], t), (t, p[j+1])],
                   {p[j]}, "A", "marked path")
    for m in range(1, limit+1, 2):
        q = path("B", m, 0, right=True)
        for n in range(3, limit+1, 2):
            p = path("A", n, 100, True, True)
            for j in range(1, n, 2):
                x, b = p[j:j+2]
                verify([p, q, [t]], [(x, b)], [(q[0], t), (t, b)],
                       {x}, "A", "separate paths")
                for h in range(1, j, 2):
                    u, d = p[h:h+2]
                    verify([p, q], [(u, d)], [(q[0], u)],
                           {d}, "", "detour cut")
                    verify([p, q, [t]], [(u, d), (x, b)],
                           [(q[0], u), (d, t), (t, b)], {x}, "A", "detour reversal")


def extra_paths(limit):
    for m in range(1, limit+1):
        for n in range(1, limit+1, 2):
            # Enter an extra BB path from E or from an AA path.
            p = path("A", m, 0, right=(m % 2 == 1))
            q = path("B", n, 100, True, True)
            fixed = [p[-1]] if m % 2 == 0 else []
            for j in range(1, n+1, 2):
                for neighbor in [q[j-1], q[j+1]]:
                    loose = [neighbor] if constrained(neighbor) else []
                    verify([p, q], [(q[j], neighbor)], [(p[0], q[j])],
                           fixed + loose, "B" if fixed else "", "extra path")

            # Move the B incidence onto an odd piece. The fixed
            # incidence can be released too, leaving a singleton.
            moving = path("B", n, 0, right=True)
            other = path("B", m, 100, right=True)
            for j in range(1, m, 2):
                verify([moving, other], [(other[j], other[j-1])],
                       [(moving[0], other[j])], [other[0], other[j-1]],
                       "B" * (1 + m % 2), "two in B")

            if m % 2:
                continue
            # From a deficient even path cut away from the fixed y.
            even = path("A", m, 0, right=True)
            odd = path("B", n, 100, right=True)
            for j in range(2, n, 2):
                released = [odd[j+1]] if j < n-1 else []
                verify([even, odd], [(odd[j], odd[j+1])], [(even[0], odd[j])],
                       [odd[0]] + released, "B", "mixed")


def links(limit):
    # Two opened cycles, plus one or two intermediate matching cuts.
    first = path("B", 4, 0)
    last = path("B", 6, 100)
    for n in range(2, limit+1, 2):
        p = path("B", n, 200, True, True)
        for j in range(1, n, 2):
            remove = [(p[j], p[j+1])]
            start = [(first[-1], p[j])]
            ends = [first[0], last[-1]]
            verify([first, last, p], remove, start + [(p[j+1], last[0])],
                   ends, "AB", "one link cut")
            for m in range(2, limit+1, 2):
                q = path("B", m, 300, True, True)
                for i in range(1, m, 2):
                    verify([first, last, p, q], remove + [(q[i], q[i+1])],
                           start + [(p[j+1], q[i]), (q[i+1], last[0])],
                           ends, "AB", "two link cuts")


if __name__ == "__main__":
    opening(20)
    reverse(20)
    extra_paths(20)
    links(20)
    for name, count in counts.items():
        print(f"{name}  {count}")
    print(f"total  {sum(counts.values())}")
