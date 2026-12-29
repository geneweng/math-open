"""Search for allocations avoiding exactly two internal slots per B vertex.

Run python3 toughness/check_thirty_allocations.py for the first three cases.
Add --full to reproduce all six counts in Section 6. This takes several minutes.
"""
from itertools import combinations_with_replacement, combinations, product
from collections import Counter
import sys

def small(a, b, l):
    n = a + b
    A = range(a)
    B = range(a, n)
    D = range(n)
    L = range(n, n + l)

    def indexes(mask, ids=D):
        return [i for i in ids if mask >> i & 1]
    tests = Counter()
    for internal in product(range(1 << a), repeat=b):
        adj = [0] * n
        for i, m in zip(B, internal):
            adj[i] = m
            for j in indexes(m, A):
                adj[j] |= 1 << i
        # Required terminal count for each nonempty constrained subset.
        need = []
        for s in range(1, 1 << n):
            z = s
            c = 0
            N = 0
            while z:
                t = z & -z
                c += 1
                while t:
                    i = (t & -t).bit_length() - 1
                    z &= ~(1 << i)
                    N |= adj[i]
                    t = (t | adj[i]) & z
            req = 2 * c + (c + 2) // 4 - (N & ~s).bit_count()
            if req > 0:
                need.append((s, req))
        need.sort(key=lambda t: -t[1])
        if need[0][1] > l:
            continue
        # Terminals are unlabeled. Their nonempty neighborhoods may repeat.
        for terms in combinations_with_replacement(range(1, 1 << n), l):
            if any((sum((bool(s & t) for t in terms)) < k for s, k in need)):
                continue
            tests['graphs'] += 1
            choices = [indexes(adj[i]) + [j for j, m in zip(L, terms) if m >> i & 1] for i in D]
            paired = [list(combinations(choices[i], 2)) for i in A]
            tripled = [[c for c in combinations_with_replacement(choices[i], 3) if c[0] != c[2] and sum((t < a for t in c)) != 2] for i in B]

            # Fill the B slots after fixing the distinct choices of A.
            def solve(rows, cap):
                if not rows:
                    return True
                for c in rows[0]:
                    if any((c.count(i) > cap[i] for i in c)):
                        continue
                    new = cap[:]
                    for i in c:
                        new[i] -= 1
                    if solve(rows[1:], new):
                        return True
                return False

            def match(rows, used):
                if not rows:
                    return solve(tripled, [2] * a + [0] * b + [2 - int(t in used) for t in L])
                return any((match(rows[1:], used.union(c)) for c in rows[0] if used.isdisjoint(c)))
            if not match(paired, set()):
                tests['failure'] += 1
                if tests['failure'] == 1:
                    print('failure', choices, flush=True)
    print(a, b, l, tests, flush=True)
    return tests
if __name__ == '__main__':
    cases = {(1, 1, 2): 4, (2, 2, 3): 165, (2, 2, 4): 6706, (2, 3, 5): 2491069, (3, 2, 5): 2491069, (3, 3, 4): 8429291}
    for sizes, count in cases.items():
        if '--full' not in sys.argv and count > 10000:
            continue
        tests = small(*sizes)
        assert tests['graphs'] == count and (not tests['failure'])
