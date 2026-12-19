"""Finite checks for the linked eight-vertex pieces in path_cover.tex.

Uses only the Python standard library. Run python3 toughness/check_links.py.
"""
from itertools import combinations, product
from collections import Counter


def subsets(items):
    items = list(items)
    for r in range(len(items) + 1):
        yield from combinations(items, r)


def edges(paths):
    return {tuple(sorted(pair)) for path in paths for pair in zip(path, path[1:])}


def forest(n, chosen):
    """Return degrees, or None on a cycle or a degree over two."""
    labels = list(range(n))
    degrees = [0] * n
    for u, v in chosen:
        a, b = labels[u], labels[v]
        if a == b or degrees[u] == 2 or degrees[v] == 2:
            return None
        degrees[u] += 1
        degrees[v] += 1
        labels = [a if label == b else label for label in labels]
    return degrees


def audit_piece():
    internal = edges([[0, 1, 2, 3, 4, 5, 6, 7, 0], [1, 3, 5, 7, 1]])
    ports = {0, 4}
    sockets = {2, 6}
    plans = {
        (0, 0): ['21345670'],
        (1, 0): ['21345670'],
        (1, 1): ['23170', '654'],
        (2, 0): ['2', '0176534'],
        (2, 1): ['2', '6543170'],
        (2, 2): ['2', '6', '071354'],
    }
    for (i, j), labels in plans.items():
        paths = [list(map(int, word)) for word in labels]
        assert sorted(sum(paths, [])) == list(range(8))
        assert edges(paths) <= internal
        needs = Counter(x for path in paths for x in (path[0], path[-1]))
        assert all(x in ports | sockets for x in needs)
        assert needs[2] == max(i, int(i + j == 0)) and needs[6] == j
        assert all(len(set(path) & sockets) <= 1 or not j for path in paths)
    choices = [d for S in subsets(internal) if (d := forest(8, S)) is not None]
    for i, j in product(range(3), repeat=2):
        best = min(sum(2 - d[v] for v in range(8) if v not in ports) - i - j
                   for d in choices if d[2]+i <= 2 and d[6]+j <= 2)
        assert best == int(i+j == 0)
    print("Local path choices checked against all 4096 edge sets.")


def deficiency(m, links):
    """Maximum Hall deficiency, with two slots per target socket."""
    result = 0
    for X in subsets(range(m)):
        N = {b for edge in links for a, b in (edge, edge[::-1]) if a//2 in X}
        result = max(result, len(X)-2*len(N))
    return result


def direct(m, possible):
    """Minimize missed pieces over link selections by subset DP.

    It suffices to consider selections acyclic even after shrinking each piece.
    Evaluate every host graph at once by taking minima over its subgraphs.
    """
    size = 1 << len(possible)
    best = [m] * size
    for mask in range(size):
        links = [pair for i, pair in enumerate(possible) if (mask >> i) & 1]
        if forest(2*m, links) is None:
            continue
        compressed = [(x//2, y//2) for x, y in links]
        # Test acyclicity only on the block graph, without a degree bound there.
        parts = list(range(m))
        for u, v in compressed:
            a, b = parts[u], parts[v]
            if a == b:
                break
            parts = [a if w == b else w for w in parts]
        else:
            best[mask] = m - len({x//2 for pair in links for x in pair})
    for i in range(len(possible)):
        b = 1 << i
        for mask in range(size):
            if mask & b:
                best[mask] = min(best[mask], best[mask ^ b])
    for mask, value in enumerate(best):
        links = [pair for i, pair in enumerate(possible) if (mask >> i) & 1]
        assert value == deficiency(m, links), (links, value)
    print(f"{m} pieces, {len(possible)} possible links, all {size} hosts passed.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so all assertions are evaluated.")
    audit_piece()
    for n in range(1, 4):
        direct(n, [(i,j) for i,j in combinations(range(2*n),2) if i//2 != j//2])
    for n in (4, 5, 6):
        direct(n, [(2*i, 2*j) for i,j in combinations(range(n),2)])
    direct(6, [(0,i) for i in range(2,12)] + [(1,i) for i in (4,6,8,10)])
