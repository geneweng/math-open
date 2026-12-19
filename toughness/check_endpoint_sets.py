"""Enumerate necessary endpoint patterns for the degree-three bound.

Requires the 'geng' executable from nauty.  The deeper path-cover
argument in three_paths.tex uses only the small table produced here.
"""
from subprocess import check_output


def decode(row):
    n = row[0] - 63
    graph = [0]*n
    pairs = ((i,j) for j in range(n) for i in range(j))
    for k, (i,j) in enumerate(pairs):
        if ((row[1+k//6]-63) >> (5-k%6)) & 1:
            graph[i] |= 1 << j
            graph[j] |= 1 << i
    return graph


def components(graph, mask):
    total = 0
    while mask:
        total += 1
        frontier = mask & -mask
        while frontier:
            mask ^= frontier
            following = 0
            while frontier:
                following |= graph[(frontier & -frontier).bit_length()-1]
                frontier &= frontier-1
            frontier = following & mask
    return total


def allowed(m):
    n = len(m)
    full = (1 << n)-1
    graph = [full ^ (1 << i) ^ row for i,row in enumerate(m)]
    lower = [max(3, x.bit_count()) for x in graph]
    upper = [x.bit_count() for x in m]
    potential = [[j for j in range(n) if m[i] & (1 << j) and
                  upper[i] >= lower[j] and upper[j] >= lower[i]]
                 for i in range(n)]
    if any(len(choices) < 3 for choices in potential):
        return None
    if any(9*components(graph, s)+4*s.bit_count() >= 42 for s in range(1, full+1)):
        return None
    outside = sum(sorted((upper[j] for j in choices),reverse=True)[2]
                  - graph[i].bit_count() for i, choices in enumerate(potential))
    return outside, tuple(sorted(x.bit_count() for x in graph))


def audit():
    for n in range(4, 9):
        rows = check_output(["geng", "-qd3", str(n)]).splitlines()
        candidates = []
        for row in rows:
            result = allowed(decode(row))
            if result is None:
                continue
            outside, degrees = result
            candidates.append(outside)
            if outside >= 2:
                m = decode(row)
                full = (1 << n)-1
                graph = [full ^ (1 << i) ^ nbrs for i,nbrs in enumerate(m)]
                if not (n == 6 and degrees == (2,)*6 and components(graph, full) == 1):
                    raise AssertionError((row, result))
        print(n, len(rows), sorted(candidates))
        expected = {6: [6], 7: [1,1], 8: [0]}.get(n, [])
        if sorted(candidates) != expected:
            raise AssertionError((n,candidates))


if __name__ == "__main__":
    audit()
