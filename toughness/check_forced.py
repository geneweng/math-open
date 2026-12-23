"""Small exhaustive tests for forcing nonmatching edges in uncontact.tex.

Bits 0,1 are in A and 2,3 in B.  Edges 02 and 13 form M.  There
are three labeled terminals in the four-vertex test. In the five-vertex
test we fix all six edges across A and B and the edges from A to the
first three of five terminals, varying the B-terminal edges. The extension search
checks the actual degrees and ignores the Hall and distance tests.
"""
from collections import Counter
from itertools import combinations


def bits(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length()-1
        mask -= bit


def assignments(n, t):
    """Enumerate labeled supergraphs of M via their additional edges."""
    edges = [(0, 3), (1, 2)]
    edges += [(a, b) for a in range(n) for b in range(n, n+t)]
    h = [0]*(n+t)
    if n == 5:
        for u, v in [(0, 3), (1, 2)] + [(a, b) for a in range(2) for b in range(4, 8)]:
            h[u] |= 1 << v
            h[v] |= 1 << u
        edges = [(a, b) for a in range(2, n) for b in range(n, n+t)]
    for mask in range(1 << len(edges)):
        if mask:
            i = (mask & -mask).bit_length()-1  # Gray code transition
            u, v = edges[i]
            h[u] ^= 1 << v
            h[v] ^= 1 << u
        yield h


def union(mask, rows):
    total = 0
    for v in bits(mask):
        total |= rows[v]
    return total


def components(mask, rows):
    count = 0
    while mask:
        reached = mask & -mask
        while True:
            new = reached | (union(reached, rows) & mask)
            if new == reached:
                break
            reached = new
        mask ^= reached
        count += 1
    return count


def cut_ok(n, h):
    g = h.copy()
    for i in range(4):
        g[i] |= 1 << (i ^ 2)
    for s in range(1, 1 << n):
        if 9*components(s, g) > 1 + 4*(union(s, g) & ~s).bit_count():
            return False
    return True


def force_sets(n, h):
    choices = [(1 << i) | (1 << j) for i in range(4)
               for j in bits(h[i]) if j > i and not (n == 5 and j == 4)]
    yield from choices
    for u, v in combinations(choices, 2):
        if not u & v:
            yield u | v


def extend(n, h, taken):
    """Search directly for a completion after deleting M and the forced ends."""
    todo = ((1 << n)-1) & ~taken
    if not todo:
        return True
    v = next(bits(todo))
    for w in bits(h[v] & ~taken):
        occupied = taken | (1 << v) | (1 << w)
        if extend(n, h, occupied):
            return True
    return False


def exact(n, h, z):
    if n == 4:
        return extend(n, h, z)
    # An unmatched vertex can be used twice, so handle it first.
    for u, v in combinations(bits(h[4] & ~z), 2):
        if extend(n, h, z | 16 | (1 << u) | (1 << v)):
            return True
    return False


def tests(n, h, z):
    blocks = [5, 10] + ([16] if n == 5 else [])
    rows = [union(b & ~z, h) for b in blocks]
    # Distinct Z-receivers have distance >= 16 precisely when
    # disconnected here, since at most three blocks exist.
    separated = True
    for row in rows:
        component = row
        for _ in rows:
            for r in rows:
                if component & r:
                    component |= r
        if (component & z).bit_count() > 1:
            separated = False
    local, full = True, True
    for s in range(1, 1 << n):
        if s & z:
            continue
        neighbors = union(s, h)
        if neighbors & s:
            continue
        required = s.bit_count() + int(bool(n == 5 and s & 16))
        required -= int(bool(n == 5 and neighbors & 16))
        if (neighbors & ~z).bit_count() >= required:
            continue
        num = sum(bool(b & s) for b in blocks)
        if num == 1:
            local = False
        if num <= 4*(neighbors & z).bit_count()-3:
            incident = [neighbors & row for row, b in zip(rows, blocks) if b & s]
            component = incident[0]
            for _ in incident:
                for r in incident:
                    if r & component:
                        component |= r
            if num == 1 or (all(incident) and component == neighbors):
                full = False
    if separated:
        assert full == local
    return full, separated


def run(n):
    counts = Counter()
    for h in assignments(n, 3 if n == 4 else 5):
        counts["graphs"] += 1
        if not cut_ok(n, h):
            continue
        counts["cut"] += 1
        for z in force_sets(n, h):
            counts["choices"] += 1
            predicted, separated = tests(n, h, z)
            feasible = exact(n, h, z)
            assert predicted == feasible, (h, z)
            counts["passed"] += predicted
            counts["separated passed"] += separated and predicted
            counts["extendible"] += feasible
    print(n, dict(counts), flush=True)


if __name__ == "__main__":
    run(4)
    run(5)
