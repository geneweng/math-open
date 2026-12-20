"""Finite steps for the unrestricted six-path bound in six_contacts.tex.

Run python3 toughness/check_six_orders.py with nauty's geng on PATH.
"""
from itertools import combinations_with_replacement, permutations
from subprocess import check_output

from check_endpoint_sets import components, decode


def endpoint_candidates(complement, minimum, cap):
    """Necessary degree and weight tests on a restricted path of type I."""
    n = len(complement)
    full = (1 << n) - 1
    graph = [full ^ (1 << i) ^ row for i, row in enumerate(complement)]
    if not any(complement[i] & complement[j] for i in range(n)
               for j in range(i) if complement[i] >> j & 1):
        return
    lo = [max(minimum, row.bit_count()) for row in graph]
    hi = [row.bit_count() for row in complement]
    pool = [{j for j in range(n) if complement[i] >> j & 1 and
             hi[i] >= lo[j] and hi[j] >= lo[i]} for i in range(n)]
    if any(len(row) < minimum for row in pool):
        return
    if sum(sorted((hi[j] for j in row), reverse=True)[minimum-1] - graph[i].bit_count()
           for i, row in enumerate(pool)) < 2:
        return
    if any(9*components(graph, s) + 4*s.bit_count() > cap
           for s in range(full, 0, -1)):
        return
    return graph, pool


def rotation_test(graph, pool, path):
    """Rotate at either end using edges of graph. A gap is the symbol n."""
    n = len(graph)
    seen = {path}
    stack = [path]
    while stack:
        current = stack.pop()
        for seq in (current, current[::-1]):
            if seq[0] == n or seq[-1] == n or seq[-1] not in pool[seq[0]]:
                return False
            for j in range(2, len(seq)):
                if graph[seq[0]] >> seq[j] & 1:
                    nxt = seq[:j][::-1] + seq[j:]
                    if nxt not in seen:
                        seen.add(nxt)
                        stack.append(nxt)
    return True


def can_be_opposite(graph, pool, a, b):
    """Try every ordering of E and every possible pattern of nonempty gaps."""
    n = len(graph)
    for middle in permutations(i for i in range(n) if i not in (a, b)):
        seq = (a,) + middle + (b,)
        required = forbidden = 0
        for j in range(n-1):
            u, v = seq[j:j+2]
            if not graph[u] >> v & 1:
                required |= 1 << j
            # Rotating across a gap would make a non-end an end.
            if (graph[a] >> v & 1) or (graph[b] >> u & 1):
                forbidden |= 1 << j
        if required & forbidden:
            continue
        optional = ((1 << (n-1)) - 1) ^ (required | forbidden)
        extra = optional
        while True:
            gaps = required | extra
            if gaps:
                path = list(seq)
                for j in reversed(range(n-1)):
                    if gaps >> j & 1:
                        path.insert(j+1, n)
                if rotation_test(graph, pool, tuple(path)):
                    return True
            if not extra:
                break
            extra = (extra-1) & optional
    return False


def endpoint_audit(minimum, cap):
    for n in range(4, 9):
        rows = check_output(["geng", f"-qd{minimum}", str(n)]).splitlines()
        filtered = survived = 0
        for row in rows:
            result = endpoint_candidates(decode(row), minimum, cap)
            if result is None:
                continue
            graph, pool = result
            filtered += 1
            opposite = [set() for _ in graph]
            for a, choices in enumerate(pool):
                for b in choices:
                    if a < b and can_be_opposite(graph, pool, a, b):
                        opposite[a].add(b)
                        opposite[b].add(a)
                if len(opposite[a]) < minimum:
                    break
            if min(map(len, opposite)) < minimum:
                continue
            survived += 1
            centers = [v for v in range(n) if not graph[v] and
                       all(opposite[x] == {v} for x in range(n) if x != v)]
            if minimum != 1 or len(centers) != 1:
                raise AssertionError((row, opposite))
        print("Ends", n, len(rows), filtered, survived)
        assert survived == ({5: 2, 6: 2}.get(n, 0) if minimum == 1 else 0)


def profiles(n):
    for pattern in combinations_with_replacement("TUVLI", 6):
        t, u, v, ell, i = (pattern.count(k) for k in "TUVLI")
        if ell+i == 0:
            continue
        b = ell - int(i == 0)
        base = 78 + 8*t + 12*u + 16*v
        r = (9*t + 8*u + 4*v + 4*(ell+b) + 3)//4
        first = base + 13*(ell+2*i)
        second = base + 13*r - 9*(b//2)
        if max(first, second) <= 4*n+9:
            yield "".join(pattern), 4*n+9-first, r


def orders(pattern, total, lower=3):
    if not pattern:
        if total == 0:
            yield ()
        return
    ch = pattern[0]
    minimum = {"T": 3, "U": 4, "V": 5, "L": 3, "I": 5}[ch]
    largest = minimum if ch in "TU" else total-3*(len(pattern)-1)
    for a in range(max(lower, minimum), largest+1):
        start = a if pattern[:2] == ch*2 else 3
        for rest in orders(pattern[1:], total-a, start):
            yield (a,) + rest


def passes_length_cut(pattern, lengths):
    for r in set(lengths):
        cost = 0
        parts = int(r < max(lengths))
        for ch, n in zip(pattern, lengths):
            removed = 0 if ch in "TUV" else n-2-int(ch == "I")
            if n <= r:
                cost += removed
                parts += 1 if ch in "TUV" else n-removed
            else:
                cost += min(removed, max(0, 2*r+2-n))
        if 4*cost < 9*(parts-1):
            return False
    return True


def order_audit(n):
    tallies = {"length": 0, "excess": 0, "leaf": 0, "saturated": 0}
    for pattern, slack, r in profiles(n):
        ell, i = pattern.count("L"), pattern.count("I")
        assert i > 0
        excess = max(0, r-ell-2*i)
        if 13*excess - 9*(excess//2) > slack:
            reason = "excess"
        elif slack < 13 and (
                9*pattern.count("T") + 8*pattern.count("U") +
                4*pattern.count("V") + 8*ell + 4*max(0, i-slack//4)
                > 4*(ell+2*i)):
            reason = "leaf"
        elif ("T" not in pattern and "U" not in pattern and
              slack < min(13, 6*i) and r == ell+2*i):
            reason = "saturated"
        else:
            reason = "length"
            for sizes in orders(pattern, n):
                if passes_length_cut(pattern, sizes):
                    raise AssertionError((n, pattern, sizes, slack, r))
        tallies[reason] += 1
        print(n, pattern, slack, r, reason)
    print(n, tallies)


if __name__ == "__main__":
    endpoint_audit(1, 42)
    endpoint_audit(3, 44)
    for order in (45, 46):
        order_audit(order)
