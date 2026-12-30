"""Exhaustive small-instance checks for both directions of Proposition 4.

Each mask is a subset of one color or of the terminals. These exchanges
operate on the allocation itself, so we do not impose the graph cuts.
Run with assertions enabled.
"""

from functools import reduce
from itertools import product
from operator import and_, or_


def masks(n):
    return range(1 << n)


def union(rows, mask):
    return reduce(or_, (x for i, x in enumerate(rows) if mask >> i & 1), 0)


def check(a, b, terminals):
    cases = forward = reverse = strict = 0
    for adj in product(masks(a), repeat=b):
        inv = [sum(1 << j for j, row in enumerate(adj) if row >> i & 1)
               for i in range(a)]
        private = [[sum((v & x) == (1 << i) for v in inv) for i in range(b)]
                   for x in masks(b)]
        internal = [[sum(min(2, (v & x).bit_count() + (v & x & p).bit_count())
                         for v in inv) for x in masks(b)] for p in masks(b)]
        for terms in product(masks(terminals), repeat=a+b):
            ty = [union(terms, y) for y in masks(a)]
            tx = [union(terms[a:], x) for x in masks(b)]
            # Maximize over Y first, given Z = L(X intersect Q).
            ext = [max(2*y.bit_count() - union(inv, y).bit_count()
                       - (z | ty[y]).bit_count() - z.bit_count() for y in masks(a))
                   for z in masks(terminals)]
            cuts = [[3*x.bit_count() - internal[p][x] + ext[tx[x & ~p]]
                     for x in masks(b)] for p in masks(b)]
            mu = list(map(max, cuts))
            for p in masks(b):
                tight = [x for x in masks(b) if cuts[p][x] == mu[p]]
                lo, hi = reduce(and_, tight), reduce(or_, tight)
                assert lo in tight and hi in tight
                for i in range(b):
                    bit = 1 << i
                    required = 1 if lo & bit else 2
                    if not p & bit and hi & bit and private[hi][i] >= required:
                        assert mu[p | bit] <= mu[p]
                        forward += 1
                        if lo & bit and private[hi][i] >= 2:
                            assert mu[p | bit] < mu[p]
                            strict += 1
                    new_terminals = terms[a+i] & ~tx[hi & ~p]
                    if p & lo & bit and (private[lo][i] == 0 or new_terminals):
                        assert mu[p - bit] <= mu[p]
                        reverse += 1
            cases += 1
    return cases, forward, reverse, strict


if __name__ == '__main__':
    print('(|A|, |B|, |L|) graphs forward reverse strict-forward')
    for dims, expected in [
        ((2, 2, 2), (4096, 4988, 11960, 490)),
        ((3, 3, 1), (32768, 123465, 273606, 12096)),
        ((3, 2, 2), (65536, 106808, 127238, 15534)),
    ]:
        result = check(*dims)
        assert result == expected
        print(dims, *result)
