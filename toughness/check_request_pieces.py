"""Local proof checks for requests.tex. Run with Python 3 from the repository root."""
from itertools import combinations, permutations, product

V = frozenset(range(8))
T = frozenset((0, 4))
A = V - T
P = frozenset((2, 6))
ODD = A - P
EDGES = {frozenset((i, (i + 1) % 8)) for i in V}
EDGES.update(frozenset((i, (i + 2) % 8)) for i in ODD)
ADJ = {i: {j for j in V if frozenset((i, j)) in EDGES} for i in V}


def subsets(vertices):
    for size in range(len(vertices) + 1):
        yield from map(frozenset, combinations(vertices, size))


def components(vertices):
    unseen = set(vertices)
    count = 0
    while unseen:
        count += 1
        todo = {unseen.pop()}
        while todo:
            neighbors = ADJ[todo.pop()] & unseen
            todo.update(neighbors)
            unseen.difference_update(neighbors)
    return count


def score(vertices):
    outside = set().union(*(ADJ[i] for i in vertices)) - vertices
    return 9 * components(vertices) - 4 * len(outside)


def is_path(order):
    return all(y in ADJ[x] for x, y in zip(order, order[1:]))


def check_piece():
    assert not any(is_path((0,) + order + (4,)) for order in permutations(A))
    maxima = [max(score(u) for u in subsets(A) if len(P & u) == k)
              for k in range(3)]
    assert maxima == [0, 1, 2]
    assert all(score(u) == len(u) for u in subsets(P))
    # At a slot vertex the missing degrees will be supplied by links.
    rows = {
        (1, 0): ("21345670",),
        (1, 1): ("23170", "654"),
        (2, 0): ("2", "0176534"),
        (2, 1): ("2", "6543170"),
        (2, 2): ("2", "6", "071354"),
    }
    for (i, j), row in rows.items():
        for flip in (False, True):
            paths = [[(-int(x) if flip else int(x)) % 8 for x in path]
                     for path in row]
            assert sorted(x for path in paths for x in path) == sorted(V)
            degrees = [0] * 8
            degrees[2], degrees[6] = (j, i) if flip else (i, j)
            for path in paths:
                assert is_path(path)
                for x, y in zip(path, path[1:]):
                    degrees[x] += 1
                    degrees[y] += 1
            assert all(degrees[x] == 2 for x in A)
            assert all(degrees[x] <= 2 for x in T)
    print("Local score maxima", maxima, "and 10 degree patterns checked")


def check_four():
    # Evaluate the 33-vertex example using the exact local score table.
    for sizes in product(range(3), repeat=4):
        full = sum(x == 2 for x in sizes)
        demand = max(0, full - 2)
        bound = max(0, (sum(sizes) - 4) // 2)
        assert demand <= bound
    path = []
    for i, order in enumerate(("21345670", "07654312", "21345670", "07654312")):
        if i == 2:
            path.append(32)
        path.extend(8*i + int(x) for x in order)
    assert sorted(path) == list(range(33))
    for x, y in zip(path, path[1:]):
        assert (32 in (x, y) or (x % 8 in T and y % 8 in T)
                or (x//8 == y//8 and y % 8 in ADJ[x % 8]))
    print("All 81 socket counts and a spanning path checked")
    print(" ".join(map(str, path)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    check_piece()
    check_four()
