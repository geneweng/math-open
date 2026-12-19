"""Independent small-instance checks for endpoints.tex and ports.cpp.

Requires nauty's geng and a C++17 compiler. Uses only the Python standard library.
Run from any directory with python3 toughness/audit_ports.py.
"""
from itertools import combinations, permutations
from pathlib import Path
from subprocess import check_output, run
from tempfile import TemporaryDirectory


def graph(vertices, edges):
    adjacency = {v: set() for v in vertices}
    for a, b in edges:
        adjacency[a].add(b)
        adjacency[b].add(a)
    return adjacency


def decode(line):
    bits = "".join(format(b - 63, "06b") for b in line[1:])
    n = line[0] - 63
    pairs = ((i, j) for j in range(n) for i in range(j))
    return graph(range(n), [e for e, b in zip(pairs, bits) if b == "1"])


def subsets(vertices):
    for i in range(len(vertices) + 1):
        for chosen in combinations(vertices, i):
            yield set(chosen)


def components(adjacency, deleted):
    left = set(adjacency) - deleted
    while left:
        block = {left.pop()}
        while True:
            frontier = set().union(*(adjacency[v] for v in block)) & left
            if not frontier:
                break
            left -= frontier
            block |= frontier
        yield block


def score(adjacency, terminals):
    return max(9 * sum(C.isdisjoint(terminals) for C in components(adjacency, U))
               - 4 * len(U) for U in subsets(adjacency))


def path(adjacency, order):
    return (set(order) == set(adjacency) and len(order) == len(adjacency)
            and all(b in adjacency[a] for a, b in zip(order, order[1:])))


def examples():
    L = graph(range(8), [(i, (i + 1) % 8) for i in range(8)]
              + [(i, (i + 2) % 8) for i in (1, 3, 5, 7)])
    assert score(L, {0, 4}) == 2
    assert not any(path(L, (0, *perm, 4)) for perm in permutations([1, 2, 3, 5, 6, 7]))
    edges = list(combinations("abcdefg", 2))
    for v, nbrs in [("u", "abde"), ("v", "acfg"), ("x", "a"), ("y", "bc")]:
        edges.extend((v, w) for w in nbrs)
    B = graph("abcdefguvxy", edges)
    assert score(B, {"x", "y"}) == 1
    assert path(B, "xaudefgvcby")
    H = graph("abcdefguv", [e for e in edges if e[0] not in "xy"])
    for cut in ("abde", "acfg"):
        assert 4*len(cut) - 9*(len(list(components(H, set(cut)))) - 1) == 7


def audit(H):
    """Brute force over permutations and both neighborhoods, without enlargement."""
    if any(9 * (len(list(components(H, U))) - 1) > 4*len(U) for U in subsets(H)):
        return 0, 0, 0
    possible = [(p[0], p[-1]) for p in permutations(H) if path(H, p)]
    choices = list(subsets(H))[1:]
    tests = failures = 0
    for A in choices:
        reached = {y for x, y in possible if x in A}
        tests += reached != set(H)
        for C in choices:
            if reached & C:
                continue
            B = {v: nbrs.copy() for v, nbrs in H.items()}
            for v, nbrs in [("x", A), ("y", C)]:
                B[v] = nbrs
                for w in nbrs:
                    B[w].add(v)
            failures += score(B, {"x", "y"}) <= 1
    return 1, tests, failures


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    examples()
    with TemporaryDirectory() as tmp:
        exe = str(Path(tmp) / "ports")
        run(["c++", "-std=c++17", "-O3", str(Path(__file__).with_name("ports.cpp")),
             "-o", exe], check=True)
        for n in range(1, 7):
            data = check_output(["geng", "-cq", str(n)])
            lines = data.splitlines()
            counts = [sum(row) for row in zip(*(audit(decode(line)) for line in lines))]
            result = list(map(int, check_output([exe], input=data).split()))
            assert result == [n, len(lines), *counts] and counts[-1] == 0
            print("verified", *result)
    print("Both examples and all connected interiors through order six passed.")
