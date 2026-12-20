"""Direct checks on the eight-vertex graph and the two-copy obstruction."""
from itertools import combinations, permutations, product


def subsets(vertices):
    for k in range(len(vertices) + 1):
        yield from map(frozenset, combinations(vertices, k))


def components(vertices, edges):
    remaining = set(vertices)
    while remaining:
        reached = {remaining.pop()}
        pending = list(reached)
        while pending:
            u = pending.pop()
            for v in list(remaining):
                if frozenset((u, v)) in edges:
                    pending.append(v)
                    reached.add(v)
                    remaining.remove(v)
        yield reached


def path(vertices, edges):
    return all(frozenset(e) in edges for e in zip(vertices, vertices[1:]))


def check_pentagon():
    count = 0
    for choices in product((0, 2), (0, 2), (1, 3), (1, 4)):
        count += 1
        edges = [(i, j) for i, j in combinations(range(4), 2)
                 if (choices[i] - choices[j]) % 5 in (1, 4)]
        assert max(sum(i in edge for edge in edges) for i in range(4)) >= 2
        for pair in combinations(range(4), 2):
            assert any((i in pair) != (j in pair) for i, j in edges)
    print("Five-cycle reservation patterns", count)


def check_rows():
    # Third column distinguishes the segment and whole-cycle requests.
    for n, requests, cyclic in (
        (5, ["02", "13", "24"], False),
        (8, ["24", "025", "57", "136"], False),
        (9, ["35", "146", "028", "247"], False),
        (7, ["13", "46", "025"], True),
        (8, ["13", "46", "17", "025"], True),
    ):
        def consecutive(a, b):
            return abs(a-b) == 1 or (cyclic and abs(a-b) == n-1)

        row = [tuple(map(int, digits)) for digits in requests]
        count = 0
        for selection in product(*row):
            count += 1
            assert any(consecutive(a, b) for a, b in combinations(selection, 2))
        for sub in subsets(range(len(row))):
            union = {x for i in sub for x in row[i]}
            centers = {i for i in (range(n) if cyclic else range(1, n-1))
                       if (i-1) % n in union and (i+1) % n in union}
            need = len(sub)
            if n == 5:
                need = (need + 1)//2
            if n == 8 and not cyclic and need == 4:
                assert {1,3,5} <= centers
                need = 3
            assert any(all(not consecutive(a, b) for a, b in combinations(s, 2))
                       for s in combinations(centers, need)), (n, cyclic, sub)
        print("Cycle" if cyclic else "Segment", n, "selections", count,
              "subcollections", 2**len(row))


def check():
    vertices = frozenset(range(8))
    edges = {frozenset((i, (i+1) % 8)) for i in vertices}
    edges.update(frozenset((i, (i+2) % 8)) for i in (1, 3, 5, 7))
    terminals = frozenset((0, 4))
    for marked, expected in [(terminals, [0,0,1,1,2,2,2,1,0]),
                             (frozenset((0,2,4,6)), [0,0,0,0,1,1,2,1,0])]:
        maximum = [0] * 9
        for deletion in subsets(vertices):
            number = sum(not marked & comp for comp in components(vertices-deletion, edges))
            maximum[len(deletion)] = max(maximum[len(deletion)], number)
        assert maximum == expected
        print("Designated", sorted(marked), maximum)

    inside = vertices - terminals
    assert not any(path((0,)+order+(4,), edges) for order in permutations(inside))
    assert path((2,1,3,4,5,6,7,0), edges)
    assert path((2,1,3,5,6,7,0), edges)  # a spare terminal can be omitted
    scores = []
    for u in subsets(inside):
        boundary = {x for x in vertices-u if any(frozenset((x,y)) in edges for y in u)}
        scores.append((bool(u), 9*sum(1 for _ in components(u, edges))-4*len(boundary)))
    assert max(v for _,v in scores) == 2
    for copies in (2, 3):
        worst = max(sum(z for _,z in row) - 4*any(a for a,_ in row)
                    for row in product(scores, repeat=copies))
        print("Copies", copies, "maximum score with one common choice", worst)
        assert worst == 2*copies - 4


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    check_pentagon()
    check_rows()
    check()
