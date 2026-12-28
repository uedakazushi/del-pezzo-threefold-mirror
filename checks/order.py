"""Reflection calculation for a clockwise order of the marked spheres.

The bits (first arm most significant) record whether the first vertex of
each arm lies between A and B.  Twists act on column vectors from the right
end of the word.  Euler pairings cannot exclude the wholly reversed order.
"""
from itertools import product


def reflection_test(p):
    a, b = "A", "B"
    m = max(p)
    arms = [[(i, j) for j in range(1, length)] for i, length in enumerate(p)]
    vertices = [a, b] + sum(arms, [])
    q = {(u, v): 2 * (u == v) for u in vertices for v in vertices}
    q[a, b] = q[b, a] = 2
    for arm in arms:
        for u, v in [(a, arm[0]), (b, arm[0]), *zip(arm, arm[1:])]:
            q[u, v] = q[v, u] = 1
    result = []
    for bits in product((0, 1), repeat=3):
        before = [arm[0] for arm, bit in zip(arms, bits) if bit]
        after = [arm[0] for arm, bit in zip(arms, bits) if not bit]
        tail = [v for arm in arms for v in arm[1:]]
        word = [a, *before, b, *after, *tail]
        initial = {v: q[v, b] for v in vertices}
        h = initial.copy()
        for vertex in reversed(word * m):
            h = {v: h[v] - h[vertex] * q[v, vertex] for v in vertices}
        assert (h == initial) == (len(set(bits)) == 1)
        result.append(h[b])
    return result


if __name__ == "__main__":
    expected = {
        (6, 3, 2): [2, -1, -1, 0, 0, -1, -1, 2],
        (4, 4, 2): [2, -2, 0, 0, 0, 0, -2, 2],
        (3, 3, 3): [2, 0, 0, 0, 0, 0, 0, 2],
    }
    for exponents, values in expected.items():
        row = reflection_test(exponents)
        print(exponents, row)
        assert row == values
