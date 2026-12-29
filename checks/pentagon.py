"""One fixed resolution, degree five. See the last part of thpentcover.tex."""
from collections import Counter
from functools import lru_cache
from graphlib import CycleError, TopologicalSorter
from itertools import combinations, product

actions = list(product(range(5), (1, -1), (1, -1)))


def swap(w):
    return w.translate(str.maketrans("XY", "YX"))


def projective(words):
    graph = TopologicalSorter()
    for j, w in enumerate(words):
        prev = None
        counters = Counter()
        for c in w:
            counters[c] += 1
            node = ((j + (c == 'Y')) % 5, counters[c])
            if prev:
                graph.add(node, prev)
            prev = node
    try:
        order = list(graph.static_order())
    except CycleError:
        return False
    for i, w in enumerate(words):
        assert ''.join("XY"[(j-i) % 5] for j, _ in order if (j-i) % 5 < 2) == w
    return True


@lru_cache(None)
def points(w):
    h = len(w)//2
    assert len(w) == 2*h and w.count('X') == w.count('Y') == h
    x = y = 0
    p = [(x, y)]
    for c in w:
        x += (c == 'X')
        y += (c == 'Y')
        p.append((x, y))
    return tuple(p)


def requirements(words):
    """For each node and grid point give the bit set of actions covering it."""
    h = len(words[0])//2
    side = (h+1)**2
    req = [0]*(5*side)
    for k, (a, b, c) in enumerate(actions):
        for j in range(5):
            w = words[(a+b*j) % 5]
            if b < 0:
                w = swap(w)
            if c < 0:
                w = w[::-1]  # complement BOTH coordinates
            for x, y in points(w):
                req[side*j+(h+1)*x+y] |= 1 << k
    return set(req)


def least(words):
    """Minimum hitting set. No special assumption on projectivity."""
    req = requirements(words)
    if 0 in req:
        return None
    # Right translate any nonempty cover to include the identity.
    req = sorted((x for x in req if not x & 1), key=lambda x: (x.bit_count(), x))
    # A smaller requirement implies every one containing it.
    small = []
    for x in req:
        if all((x & y) != y for y in small):
            small.append(x)

    @lru_cache(None)
    def feasible(rows, n):
        if not rows:
            return True
        if not n:
            return False
        # Pairwise disjoint requirements need different actions.
        k = used = 0
        for x in rows:
            if not x & used:
                used |= x
                k += 1
                if k > n:
                    return False
        options = rows[0]
        while options:
            bit = options & -options
            if feasible(tuple(y for y in rows if not bit & y), n-1):
                return True
            options ^= bit
        return False

    return next(n for n in range(1, 21) if feasible(tuple(small), n-1))


def column(h, b):
    return 'X'*b+'Y'*h+'X'*(h-b)


def balanced(h, b):
    if 2*b > h:
        return swap(balanced(h, h-b))
    return 'X'*b+'Y'*(h-b)+'X'*(h-b)+'Y'*b


def reduced_four(B):
    w = ('YYYYXXXX', 'YYYXYXXX', 'YYXXXXYY')
    out = [w[b] if b <= 2 else swap(w[4-b]) for b in B]
    out[0] = ('XYYY' if B[0] == 1 else 'XYYX')+out[0][4:]
    assert [points(v)[4][0] for v in out] == list(B)
    return out


def check_four():
    dist = Counter()
    for B in product([1, 2], *[range(5)]*4):
        if {min(b, 4-b) for b in B} == {0, 1, 2}:
            dist[least(reduced_four(B))] += 1
    assert dist == {10: 144, 11: 456, 12: 160, 13: 8}, dist
    for b in [1, 3]:
        ws = reduced_four((2, 0, b, b, 0))
        req = requirements(ws)
        # Independent direct test of all 12-element subsets.
        assert all(any(not x & sumset for x in req)
                   for sumset in (sum(1 << i for i in sub)
                                  for sub in combinations(range(20), 12)))
    print('h=4, 768 reduced cases (number of actions, frequency):', sorted(dist.items()))


def special(h, b, star):
    if 2*b > h:
        return swap(special(h, h-b, star))
    if b not in (1, 2):
        return balanced(h, b)
    L = 'YYY'+'X'*b+'Y'*(h-b-3)
    first = 'XYYX'+'Y'*(h-4) if star else L
    return first+swap(L[::-1])


def extremal(h, p, upper):
    """Examples in the tables. p is True for a projective model."""
    if h == 1:
        B = (0, 1, 1, 1, 1) if p else (0,)*5
    elif not upper:
        k = h//2
        if p:
            B = {2: (0, 2, 0, 1, 1), 3: (0, 3, 1, 2, 2), 4: (0, 4, 1, 2, 3)
                 }.get(h, (0, 2, min(3, k), h-1, k))
        else:
            B = {2: (0, 0, 0, 1, 1), 3: (0, 0, 0, 1, 2), 4: (0, 0, 1, 1, 2)
                 }.get(h, (0, 1, 2, min(3, k), k))
            if h != 3:
                return [column(h, b) for b in B]
    elif h <= 3:
        if not p:
            return [column(h, b) for b in (0, 1, 1, 1, 1)]
        B = (0, 1, 1, 1, 1) if h == 2 else (0, 1, 1, 2, 1)
    elif h == 4:
        b = 3 if p else 1
        return reduced_four((2, 0, b, b, 0))
    else:
        k = h//2
        if p:
            B = (0, 1, 1, 3, 3) if h == 5 else (0, 1, 3, h-2, k)
        else:
            B = (0, 1, 2, k if k > 2 else 1, 3 if k == 4 else 1)
        ws = [special(h, b, i == (3 if p else 2)) for i, b in enumerate(B)]
        assert sum(points(w)[3] in ((1, 2), (2, 1))
                   for word in ws for w in (word, word[::-1])) == 1
        return ws
    return [balanced(h, b) for b in B]


if __name__ == '__main__':
    for h in range(1, 10):
        counts = []
        for p in (True, False):
            for upper in (False, True):
                words = extremal(h, p, upper)
                assert projective(words) == p, (h, p, upper, words)
                counts.append(least(words))
        lo = [2, 4, 5, 5][h-1] if h <= 4 else 10
        hi = [2, 10, 10, 13][h-1] if h <= 4 else 20
        assert counts == [lo, hi, lo+(h == 4), hi], (h, counts)
        print(h, counts)
    check_four()
