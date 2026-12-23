"""Small exhaustive tests for the simultaneous opening criterion in maximum.tex."""

from itertools import combinations, combinations_with_replacement, product


def rank(n, edges):
    """Count vertices minus components by relabeling merged components."""
    label = list(range(n))
    for u, v in edges:
        a, b = label[u], label[v]
        if a != b:
            label = [a if k == b else k for k in label]
    return n - len(set(label))


def deficit(n, family):
    return max(len(group) - rank(n, (e for color in group for e in color))
               for size in range(len(family) + 1)
               for group in combinations(family, size))


def acyclic(n, choices):
    """Check the selected multigraph independently by peeling leaves."""
    neighbors = [[] for _ in range(n)]
    for u, v in choices:
        neighbors[u].append(v)
        neighbors[v].append(u)
    todo = [u for u, row in enumerate(neighbors) if len(row) == 1]
    while todo:
        u = todo.pop()
        if neighbors[u]:
            v = neighbors[u].pop()
            neighbors[v].remove(u)
            if len(neighbors[v]) == 1:
                todo.append(v)
    return not any(neighbors)


def fewest_omissions(n, family):
    for size in range(len(family), 0, -1):
        for subfamily in combinations(family, size):
            if any(acyclic(n, choice) for choice in product(*subfamily)):
                return len(family) - size
    return len(family)


def closed_trees(n, family):
    """Count components in which the available pairs form rings joined as a tree."""
    # Find nontrivial components of the union by merging intersecting sets.
    components = []
    for color in family:
        for edge in color:
            group = set(edge)
            for old in components.copy():
                if group & old:
                    group.update(old)
                    components.remove(old)
            components.append(group)
    # Bipartite incidence graph of colors and union components.
    adj = [set() for _ in range(len(family) + len(components))]
    rings = set()
    for j, group in enumerate(components, len(family)):
        for i, color in enumerate(family):
            if any(a in group for a, b in color):
                adj[i].add(j)
                adj[j].add(i)
        if len(adj[j]) == len(group):
            rings.add(j)
    answer = 0
    unseen = set(range(len(adj)))
    while unseen:
        block = {unseen.pop()}
        todo = list(block)
        while todo:
            more = adj[todo.pop()] & unseen
            unseen -= more
            block |= more
            todo.extend(more)
        if (all(i < len(family) or i in rings for i in block)
                and sum(len(adj[i]) for i in block) == 2 * (len(block) - 1)):
            answer += 1
    return answer


def check(n, k):
    pairs = list(combinations(range(n), 2))
    colors = [c for size in range(len(pairs) + 1) for c in combinations(pairs, size)]
    tested = bounded = sufficient = 0
    for family in combinations_with_replacement(colors, k):
        q = deficit(n, family)
        if q != fewest_omissions(n, family):
            raise AssertionError((family, q))
        tested += 1
        if any(sum(any(x in e for e in c) for c in family) > 2 for x in range(n)):
            continue
        bounded += 1
        if q != closed_trees(n, family):
            raise AssertionError((family, q))
        if all(family) and sum(len(c) == 1 for c in family) <= 1:
            if q:
                raise AssertionError(family)
            sufficient += 1
    print(n, k, tested, bounded, sufficient)


if __name__ == "__main__":
    for n, k in [(3, 4), (4, 3), (5, 2)]:
        check(n, k)
