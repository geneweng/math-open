"""Integer inequalities in thirty_four.tex. Run with assertions enabled."""

from check_thirty_two import oriented
from check_twenty_three import eta, fan, lower


def narrow_cut():
    """Only the 41 by 41 cut can have a color excess below eleven."""
    assert lower(31) == 41 and lower(32) == 43 and eta(42) == 11
    assert not list(oriented(31, 4))
    small = {row for row in oriented(31, 3) if row[1:3] == (41, 41)}
    assert small == {
        (19, 41, 41, 9, 32, 32, 31, 0, 0, 0, 0),
        (20, 41, 41, 10, 33, 33, 33, 0, 1, 0, 0),
    }
    assert fan(33, 0, 10, False) == 33
    print("Local cut of size 41 by 41 at M >= 3:", len(small), "distinct rows")


def full(q, a, b, deficit):
    """Full ordinary sets, with S minimal at these sets."""
    for h in range(deficit, q - deficit + 1):
        first = h + (eta(a) + eta(b) + deficit + 1) // 2
        for c in range(first, 4 * (q - h - deficit) + 2):
            lost = 0 if deficit == 2 else q - h - deficit - eta(c)
            for k in range(h + 1):
                m = h - k
                if a == b and k > m:
                    continue
                x, y = max(a - k, c - lost), max(b - m, c - lost)
                budget = h - deficit - eta(x) - eta(y)
                for u in range(budget + 1):
                    v = budget - u
                    if a == b and k == m and u > v:
                        continue
                    f = fan(x, u, k, deficit == 2)
                    g = fan(y, v, m, deficit == 2)
                    if f > min(c, b - m) or g > min(c, a - k):
                        continue
                    if deficit == 2 and c > min(a - k, b - m):
                        continue
                    yield deficit, h, k, c, x, y, u, v, f, g


def balanced():
    q = 34
    assert lower(q) == 45 and lower(q + 1) == 47
    rows = sorted(row for deficit in range(2, (2 * q + 8) // 17 + 1)
                  for row in full(q, 45, 45, deficit))
    assert rows == [(2, 20, 10, c, 35, 35, 0, 0, 32, 32)
                    for c in range(32, 36)] + [
        (2, 21, 10, 34, 35, 34, 0, 1, 32, 34),
        (2, 22, 11, 34, 34, 34, 1, 1, 34, 34),
        (3, 21, 10, 35, 35, 34, 0, 0, 32, 35),
    ]
    print("M h k c x y u v F(k) G(m)")
    for deficit, h, k, c, x, y, u, v, f, g in rows:
        print(deficit, h, k, c, x, y, u, v, f, g)
        m = h - k
        assert min(45 - k - g, 45 - m - f) <= 3
        for base, slack, size in ((x, u, k), (y, v, m)):
            for j in range(1, size + 1):
                bound = fan(base, slack, j, deficit == 2)
                assert bound >= max(2*j + 1, 3*j - slack)
        if v and not u:
            assert c == g and c - f <= 2
        if u:
            assert c == f == g == 45 - k == 45 - m
    print("Checked", len(rows), "full-color rows and all reservation bounds.")


if __name__ == "__main__":
    narrow_cut()
    balanced()
