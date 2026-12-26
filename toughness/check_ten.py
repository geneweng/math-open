"""Local finite verifications for the shared-terminal paper.

Run python3 toughness/check_ten.py from the repository root.
Pass --requests to regenerate the whole-graph certificates through order ten.
"""
from itertools import combinations, combinations_with_replacement, permutations, product
from pathlib import Path
from subprocess import PIPE, Popen, run
from tempfile import TemporaryDirectory
import os
import sys


def union(rows):
    choice = 0
    for row in rows:
        choice |= row
    return choice


def five_pairs():
    # Bits 0,1 are the first color, 2,3 the second. The row already
    # specifies both end lists because each contact has a fixed color.
    masks = [u | v for u in (1, 2, 3) for v in (4, 8, 12)]
    count = 0
    for rows in combinations_with_replacement(masks, 5):
        if any(union(part).bit_count() < k for k in range(1, 5)
               for part in combinations(rows, k)):
            continue
        count += 1
        # Reverse the path if necessary to start with a first color contact.
        assert any(all(p[i] & p[i+1] & c for i, c in enumerate((a, b, 3-a, 12-b)))
                   for p in permutations(rows) for a, b in product((1, 2), (4, 8))), rows
    assert count == 855
    print('Five pairs:', count, 'contact patterns')


def local_cover(edges, old, linked, constrained):
    # Edges represent paths through the added pairs. At most one
    # outside path can have two old contacts when |old| <= 3.
    degree = [int(v in old) for v in range(9)]
    comp = list(range(9))
    if linked:
        comp[linked[0]] = linked[1]
    for u, v in edges:
        a, b = comp[u], comp[v]
        if a == b:
            return False
        comp = [a if x == b else x for x in comp]
        degree[u] += 1
        degree[v] += 1
    return max(degree) <= 2 and all(degree[v] == 2 for v in constrained)


def three_pairs():
    # 0,1,2 are own terminals, 3..6 extras, 7,8 constrained.
    # One representative contact per extra suffices. Extra terminals
    # can be permuted since all possible outside states are checked.
    cases = 0
    for extra in combinations_with_replacement(range(6), 4):
        lists = [{v // 2, 7 + v % 2} for v in range(6)]
        for t, v in enumerate(extra, 3):
            lists[v].add(t)
        choices = [tuple(zip(s[::2], s[1::2])) for s in product(*lists)]
        for k in range(4):
            for old in combinations(range(9), k):
                for linked in [None, *combinations(old, 2)]:
                    assert any(local_cover(edges, old, linked, (7, 8))
                               for edges in choices), (extra, old, linked)
                    cases += 1
    print('Three pairs with nine neighbors:', cases, 'restorations')


def request_certificates():
    expected = [1, 2, 3, 7, 13, 35, 88, 303, 1119, 5479, 32303]
    src = Path(__file__).with_name('check_requests.cpp')
    with TemporaryDirectory() as tmp:
        exe = Path(tmp) / 'requests'
        run(['c++', '-std=c++17', '-O3', src, '-o', exe], check=True)
        env = {k: v for k, v in os.environ.items()
               if k not in ('MAXIMUM', 'CAPACITY', 'SHOW')}
        env['GROUPED'] = '1'
        for n, total in enumerate(expected[:11 if '--eleven' in sys.argv else 10], 1):
            # Do not use -c. All bipartite graphs, including disconnected
            # ones, must be certified for the outside flow.
            with Popen(['geng', '-bq', str(n)], stdout=PIPE) as generator:
                line = run([exe], stdin=generator.stdout, stdout=PIPE,
                           env=env, text=True, check=True).stdout
                assert generator.wait() == 0
            order, checked, nodes, selections, maximum, failures = map(int, line.split())
            assert (order, checked, failures) == (n, total, 0)
            print(line.strip(), flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    five_pairs()
    three_pairs()
    if '--requests' in sys.argv or '--eleven' in sys.argv:
        request_certificates()
