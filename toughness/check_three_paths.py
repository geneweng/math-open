"""Exhaustive checks for the three-triangle criterion in three_paths.tex.

A segment of a triangle has two available ends. A path of the centre
has 0, 1, or 2 ends in the attachment set. Start with these as separate
paths and join compatible ends of distinct paths in all possible ways.
No graph libraries are needed. Run python3 toughness/check_three_paths.py.
"""
from functools import lru_cache
from itertools import combinations, product


@lru_cache(maxsize=None)
def possible(parts):
    """Each pair gives remaining centre ends and triangle ends of one path."""
    if len(parts) <= 2:
        return True
    if any(sum(x[i] for x in parts) < len(parts) - 2 for i in (0, 1)):
        return False
    seen = set()
    for i, j in combinations(range(len(parts)), 2):
        a, b = parts[i]
        c, d = parts[j]
        if not (a * d or b * c):
            continue
        pair = (parts[i], parts[j])
        if pair in seen:
            continue
        seen.add(pair)
        merged = (a + c - 1, b + d - 1)
        rest = parts[:i] + parts[i + 1:j] + parts[j + 1:]
        if possible(tuple(sorted(rest + (merged,)))):
            return True
    return False


def profiles(r):
    for b in range(r + 1):
        for u in range(r - b + 1):
            yield b, u, r - b - u


def audit():
    counts = [0, 0]
    # Include the first order beyond each upper bound.
    for clique, limit in [(True, 5), (False, 11)]:
        totals = {sum(t) for t in product([1] if clique else [1, 2, 3], repeat=3)}
        for r in range(1, limit + 2):
            for b, u, z in profiles(r):
                paths = ((0, 0),) * b + ((1, 0),) * u + ((2, 0),) * z
                valid = any(possible(tuple(sorted(paths + ((0, 2),) * t)))
                            for t in sorted(totals))
                predicted = r <= limit and b <= 1 and z > b and (clique or 2*b + u <= 4)
                if valid != predicted:
                    raise AssertionError((b, u, z, clique, valid, predicted))
                counts[int(clique)] += 1
    print(f"Verified {counts[0]} general profiles and {counts[1]} clique profiles.")


if __name__ == "__main__":
    audit()
