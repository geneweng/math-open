"""Exhaustive local checks for Shared terminals and the 9/4 conjecture.

Run python3 toughness/check_twelve.py. No external packages are required.
"""

from itertools import combinations, combinations_with_replacement, permutations, product


def union(rows):
    mask = 0
    for row in rows:
        mask |= row
    return mask


def overflow(rows, a, b):
    # A degree-two sender with just one contact must use that contact,
    # a terminal contact (if available), or the single missing choice.
    excess = 0
    for start, end in ((0, a), (a, a + b)):
        side = (1 << end) - (1 << start)
        for v in range(start, end):
            count = sum((r & side) == (1 << v) for r in rows)
            excess += max(0, count - 2)
    return excess


def patterns(k, a, b):
    # Contact masks. All five-unit patterns can be checked without
    # imposing the matching test. With six units we use its necessary
    # inequalities on the constrained contacts.
    terminal = k - 1 - a - b
    masks = range(1, 1 << (a + b))
    left = (1 << a) - 1
    full = [x for x in masks if x & left and x >> a]
    partial = [x for x in masks if not (x & left and x >> a)]
    for missing in range(terminal + 1):
        for part in combinations_with_replacement(full, k - missing):
            for rest in combinations_with_replacement(partial, missing):
                rows = tuple(sorted(part + rest))
                if overflow(rows, a, b) + missing > 1 + terminal:
                    continue
                if k == 6 and any(union(c).bit_count() + terminal < j
                                  for j in range(1, k) for c in combinations(rows, j)):
                    continue
                yield rows


def transformations(a, b):
    # Relabel within the two color classes.
    for low, high in product(permutations(range(a)), permutations(range(a, a + b))):
        yield [sum(1 << p for j, p in enumerate(low + high) if (r >> j) & 1)
               for r in range(1 << (a + b))]


def options(i, row, a, b, split):
    # An edge represents a path through both ends of a unit, or two
    # edges represent separate paths through the ends of a split pair.
    own = a + b + i
    left = [v for v in range(a) if (row >> v) & 1] + [own]
    right = [v for v in range(a, a + b) if (row >> v) & 1] + [own]
    paths = [((x, y),) for x in left for y in right if x != y]
    if split:
        paths.extend(product(combinations(left, 2), combinations(right, 2)))
    return paths


def check_five(rows, states):
    choices = [options(i, row, 2, 2, False) for i, row in enumerate(rows)]
    remaining = set(states)
    for selection in product(*choices):
        degree = [0] * 9
        comp = list(range(9))
        for ((x, y),) in selection:
            u, v = comp[x], comp[y]
            if degree[x] == 2 or degree[y] == 2 or u == v:
                break
            degree[x] += 1
            degree[y] += 1
            comp = [u if c == v else c for c in comp]
        else:
            # The own terminals occur in one unit each. They get degree
            # at most one, so only a full old terminal can block a path.
            required = tuple(i for i in range(4) for _ in range(2 - degree[i]))
            if len(required) > 2:
                continue
            for old in tuple(remaining):
                if tuple(v for v in old if v < 4) == required and all(
                        degree[v] + old.count(v) <= 2 for v in old):
                    remaining.remove(old)
            if not remaining:
                return
    raise AssertionError((rows, remaining))


def check_six(rows, a, b, states):
    n = a + b
    choices = [options(i, row, a, b, True) for i, row in enumerate(rows)]
    choices.sort(key=len)

    def visit(i, free, comp):
        if i == 6:
            return not any(free[:n])
        for edges in choices[i]:
            updated = free.copy()
            labels = comp
            for x, y in edges:
                u, v = labels[x], labels[y]
                if not updated[x] or not updated[y] or u == v:
                    break
                updated[x] -= 1
                updated[y] -= 1
                labels = [u if c == v else c for c in labels]
            else:
                if visit(i + 1, updated, labels):
                    return True
        return False

    for old in states:
        free = [2 - old.count(v) for v in range(n + 6)]
        if not visit(0, free, list(range(n + 6))):
            raise AssertionError((rows, old))


def run():
    for k, a, b in ((5, 2, 2), (6, 2, 3), (6, 2, 2)):
        states = [old for size in range(8 - k)
                  for old in combinations_with_replacement(range(k + a + b), size)]
        maps = list(transformations(a, b))
        total = checked = 0
        for rows in patterns(k, a, b):
            total += 1
            if k == 6 and any(tuple(sorted(m[r] for r in rows)) < rows for m in maps):
                continue
            if k == 5:
                check_five(rows, states)
            else:
                check_six(rows, a, b, states)
            checked += 1
        print(k, a, b, total, checked, len(states), checked * len(states), flush=True)


if __name__ == '__main__':
    run()
