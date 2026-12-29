"""Finite checks for Braids, Sections 2, 5–7. Run python3 checks/braids.py."""
from collections import Counter
from itertools import combinations
from math import comb, gcd

from flops import data, paths
from numerics import table


def components(m, edges):
    """Connected pieces of the locus of positive-dimensional fibres."""
    links = {("c", i): set() for i, a in enumerate(m) if a > 1}
    for j, edge in enumerate(edges):
        p = ("p", j)
        links[p] = set()
        for i in edge:
            c = ("c", i)
            if c in links:
                links[c].add(p)
                links[p].add(c)
    out = []
    while links:
        todo = [next(iter(links))]
        seen = set()
        while todo:
            v = todo.pop()
            if v not in seen:
                todo.extend(links.pop(v))
                seen.add(v)
        out.append(seen)
    return out


def rotation(m, edges, q):
    """Lengths of orbits with at most one fixed point on every local slice."""
    for i, j in edges:
        group_sizes = []
        for a in (m[i], m[j]):
            orbits, fixed = divmod(a, q)
            group_sizes.extend([q]*orbits + [1]*fixed)
        if group_sizes.count(1) > 1:
            return False
        assert sum(group_sizes) == m[i]+m[j]
    return True


def restrict_full(colors, chosen):
    """Move the last strand to the front repeatedly. Track original labels."""
    n = len(colors)
    w = list(enumerate(colors))
    original = w[:]
    sub = []
    mixed = Counter()
    for _ in range(n):
        for j in range(n-1, 0, -1):
            a, b = w[j-1], w[j]
            if a[1] in chosen and b[1] in chosen:
                sub.append((a[0], b[0]))
                mixed[a[1], b[1]] += 1
            w[j-1], w[j] = b, a
    assert w == original
    return sub, mixed


def local_tests(m, n):
    """All words of the given two multiplicities. Detect a prefix by two cuts."""
    seen = set()
    for path in paths(m, n):
        cuts = tuple((i+j, i+2*j) for i, j in path[:-1])
        assert all(0 <= x < m+n and 0 <= y < m+2*n for x, y in cuts)
        assert [(2*x-y, y-x) for x, y in cuts] == path[:-1]
        assert cuts not in seen
        seen.add(cuts)
        colors = [int(a[1] != b[1]) for a, b in zip(path, path[1:])]
        word, counts = restrict_full(colors, {0, 1})
        assert len(word) == (m+n)*(m+n-1)
        assert counts[0, 1] == counts[1, 0] == m*n
        for k, a in enumerate((m, n)):
            assert counts[k, k] == a*(a-1)
            strand_ids = [idx for idx, c in enumerate(colors) if c == k]
            expected, _ = restrict_full([k]*a, {k})
            actual, _ = restrict_full(colors, {k})
            assert actual == [(strand_ids[u], strand_ids[v]) for u, v in expected]
    assert len(seen) == comb(m+n, n)
    return len(seen)


def main():
    reference = [
        (8, 1, 16, 17), (7, 1, 13, 15), (6, 1, 10, 13), (5, 1, 7, 11),
        (5, 5, 5, 10), (3, 3, 3, 6),
        (2, 2, 2, 4), (2, 2, 2, 4), (2, 2, 2, 4),
    ]
    local = set()
    rows = list(table())
    assert len(rows) == len(reference)
    print("d rho   nodes  center  abelianization (h=1, h>=2)")
    for (d, rho, *_), ref in zip(rows, reference):
        base, edges = data(d, rho)
        assert set(range(len(base))) == {i for e in edges for i in e}
        local.update(tuple(sorted((base[i], base[j]))) for i, j in edges)
        for h in range(1, 65):
            m = [x*h for x in base]
            cc = components(m, edges)
            ab = [a*(a-1) for a in m if a > 1] + [m[i]*m[j] for i, j in edges]
            assert len(ab) == ref[2 if h == 1 else 3]
            assert len(cc) == (ref[1] if h == 1 else 1)
            if h == 1:
                assert len(edges) == ref[0]
                print(d, rho, *ref)
            divisor = 0
            for entry in ab:
                divisor = gcd(divisor, entry)
            assert divisor == h*(2 if d <= 4 and h % 2 else 1)
            for q in range(2, 130):
                answer = rotation(m, edges, q)
                assert answer == (h % q == 0 or (d <= 4 and q == 2))
                if answer:
                    assert divisor % q == 0
            if d == h == 3:
                assert divisor == 6 and not rotation(m, edges, 6)
    print("Local shuffles checked:", sum(local_tests(*sizes) for sizes in local))
    print("Component ranks and root tests for 1<=h<=64, 2<=q<=129 passed.")


if __name__ == "__main__":
    main()
