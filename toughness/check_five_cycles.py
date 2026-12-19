"""Necessary cut and contact conditions for a factor with five cycles.

The order of the cycles is fixed. All labelled graphs on their indices
are tested. This is a separate verification from three_search.cpp.
"""
from itertools import combinations, product
from functools import lru_cache

ALL = 31
PAIRS = tuple(combinations(range(5), 2))


def union(sets):
    result = 0
    for s in sets:
        result |= s
    return result


def indices(mask):
    while mask:
        yield (mask & -mask).bit_length() - 1
        mask &= mask - 1


def components(graph, mask):
    count = 0
    while mask:
        count += 1
        queue = mask & -mask
        while queue:
            mask ^= queue
            queue = mask & union(graph[i] for i in indices(queue))
    return count


@lru_cache(None)
def maximal_sets(n, degree, conflicts):
    """All inclusion-maximal lists of admissible nonempty contact sets."""
    full = (1 << n) - 1
    forbidden = [[] for _ in range(degree)]
    for i, j in conflicts:
        forbidden[i].append(j)
        forbidden[j].append(i)

    def neighbors(mask):
        return ((mask << 1) | (mask >> 1) | (mask >> (n - 1))
                | ((mask & 1) << (n - 1))) & full

    def visit(chosen):
        i = len(chosen)
        if i == degree:
            if union(chosen).bit_count() < 2:
                return
            for k in range(degree):
                blocked = union(neighbors(chosen[j]) for j in forbidden[k])
                if (blocked | chosen[k]) != full:
                    return
            yield chosen
            return
        allowed = full ^ union(neighbors(chosen[j]) for j in forbidden[i] if j < i)
        use = allowed
        while use:
            yield from visit(chosen + (use,))
            if all(j < i for j in forbidden[i]):
                break  # no later contact can prevent enlargement
            use = (use - 1) & allowed

    return tuple(visit(()))


@lru_cache(None)
def profiles(n, nbrs, conflicts):
    return {tuple(union(row[j] for j, v in enumerate(nbrs)
                        if mask & (1 << v)).bit_count() for mask in range(32))
            for row in maximal_sets(n, len(nbrs), conflicts)}


def passes(graph, orders):
    choices = []
    for t in range(5):
        nbrs = tuple(indices(graph[t]))
        conflicts = []
        for i, j in combinations(range(len(nbrs)), 2):
            a, b = indices(ALL ^ (1 << t) ^ (1 << nbrs[i]) ^ (1 << nbrs[j]))
            if graph[a] & (1 << b):
                conflicts.append((i, j))
        options = profiles(orders[t], nbrs, tuple(conflicts))
        if not options:
            return False
        choices.append(options)
    tests = [(mask, tuple(indices(ALL ^ mask)), components(graph, mask))
             for mask in range(1, ALL)]
    for choice in product(*choices):
        for mask, outside, kept_count in tests:
            cost = sum(choice[i][mask] for i in outside)
            left = sum(1 << i for i in outside if choice[i][mask] < orders[i])
            if 9*(kept_count + components(graph, left)) - 4*cost > 12:
                break
        else:
            return True
    return False


def audit(orders):
    connected = survivors = 0
    for edges in range(1 << len(PAIRS)):
        graph = [0]*5
        for e in indices(edges):
            x, y = PAIRS[e]
            graph[x] |= 1 << y
            graph[y] |= 1 << x
        if components(graph, ALL) != 1:
            continue
        connected += 1
        survivors += passes(graph, orders)
    print(orders, connected, survivors)
    return connected, survivors


if __name__ == "__main__":
    for orders in [(3,3,3,3,3), (3,3,3,3,4), (3,3,3,3,5),
                   (3,3,3,4,4), (3,3,3,4,5), (3,3,4,4,4)]:
        if audit(orders) != (728, 0):
            raise AssertionError(orders)
    # A control with contact patterns passing the necessary tests.
    if not audit((3,3,3,3,6))[1]:
        raise AssertionError("The control should have survivors.")
