"""Reflection calculation for a clockwise order of the marked spheres.

The bits (first arm most significant) record whether the first vertex of
each arm lies between A and B.  Twists act on column vectors from the right
end of the word.  Euler pairings cannot exclude the wholly reversed order.
"""
from itertools import product
from math import gcd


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
    # Check the full integral action on K_0 of the orbifold curve.
    # The shifted simple at the j-th vertex has class (-1)^(j-1) S_{1-j}.
    word = vertices
    for vertex in vertices:
        h = {v: int(v == vertex) for v in vertices}
        for count in range(1, m + 1):
            for s in reversed(word):
                h[s] -= sum(h[u] * q[u, s] for u in vertices)
            if count == 1:
                target = dict.fromkeys(vertices, 0)
                if vertex in (a, b):
                    # omega = pi^*O(1) (-sum of the three stack points).
                    target[a] = -int(vertex == b)
                    target[b] = 1 + int(vertex == b)
                    for arm in arms:
                        target[arm[0]] = -1
                else:
                    i, j = vertex
                    if j + 1 < p[i]:
                        target[i, j + 1] = -1
                    else:
                        # The absent simple S_1 is the regular representation
                        # minus all the other simples at this stack point.
                        sign = (-1) ** (j - 1)
                        target[a], target[b] = -sign, sign
                        for u in arms[i]:
                            target[u] = sign * (-1) ** u[1]
                assert h == target, (p, vertex, h, target)
            if count == m:
                assert h == {v: int(v == vertex) for v in vertices}
    return result


def intermediate_fibres(p, d):
    m = max(p)
    signatures = {1: [], 2: [2] * 4, 3: [3] * 3, 4: [4, 4, 2], 6: [6, 3, 2]}
    for e in range(1, m + 1):
        if m % e:
            continue
        a = m // e
        signature = []
        for length in p:
            # A Q-orbit with stabilizer mu_length splits into this many
            # Q_e-orbits, with stabilizer the kernel of chi^a on mu_length.
            stabilizer = gcd(length, a)
            split, rem = divmod(e * stabilizer, length)
            assert rem == 0
            if stabilizer > 1:
                signature.extend([stabilizer] * split)
        assert sorted(signature, reverse=True) == signatures[a]
        central_euler = 0 if a == 1 else 2 + sum(r - 1 for r in signature)
        assert central_euler + d * e + e == 12
        if a > 1:
            assert sum(a - a // r for r in signature) == 2 * a
        print("d, e, a, signature, Euler", d, e, a, signature, central_euler)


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
        intermediate_fibres(exponents, {6: 1, 4: 2, 3: 3}[max(exponents)])
