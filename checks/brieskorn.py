"""Direct finite linear algebra for the twisted de Rham relations in brieskorn.tex.

The matrix columns are the unreduced operators d_i V + u d_i on monomials.
Only the u power is truncated in a column, even at the last y exponent.
Uses the Python standard library.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import factorial, lcm, prod


def w(a, j):
    return j - sum(j // b for b in a)


def profile(a):
    period = lcm(*a)
    assert sum(period // b for b in a) > period
    high = 0
    for j in range(1, period + 1):
        value = w(a, j)
        high = max(high, value)
        if value < 0:
            return high, j
    raise ValueError("no descent")


def compositions(total, length):
    if total < 0:
        return
    if length == 1:
        yield (total,)
        return
    for i in range(total + 1):
        for v in compositions(total-i, length-1):
            yield (i, *v)


def shift(row, i, d):
    return (*row[:i], row[i]+d, *row[i+1:])


def raw_column(a, k, row, z):
    # Exponents in a row are u, y, x_1,...,x_m. z>=1 denotes y or x_i.
    data = Counter()
    if z > 1:
        b = a[z-2]
        data[shift(row, z, b-1)] += b
    data[tuple(v + (i > 0 and i != z) for i, v in enumerate(row))] -= 1
    if row[0] < k and row[z]:
        data[shift(shift(row, 0, 1), z, -1)] += row[z]
    return {r: c for r, c in data.items() if c}


def columns(a, k, bound):
    # Inputs to D_z with invariant output. The sum of powers of P_i
    # and u has the required weight minus the weight of the minimal input.
    for z in range(1, len(a)+2):
        for j in range(bound+1+(z == 1)):
            rem = [(j+(z == i)-(z == 1)) % b for i, b in enumerate(a, 2)]
            # Determine the weight from the product term in D_z.
            power_y = j + (z != 1)
            base = power_y + sum((e+(i != z)-power_y)//b
                                 for i, (b, e) in enumerate(zip(a, rem), 2))
            for u, *v in compositions(k-base, len(a)+1):
                if u <= k:
                    x = tuple(e+b*t for e, b, t in zip(rem, a, v))
                    yield raw_column(a, k, (u, j, *x), z)


def solve_column(basis, data):
    # Return the remainder modulo a basis; install no new relation here.
    v = {r: Fraction(c) for r, c in data.items()}
    while v:
        pivot = min(v)
        if pivot not in basis:
            break
        scale = v[pivot]
        for row, c in basis[pivot].items():
            t = v.get(row, 0) - c*scale
            if t:
                v[row] = t
            else:
                v.pop(row, None)
    return v


def detector(a, k):
    # The lower-bound functional, evaluated before any reduction.
    lambdas = [Fraction(1)]
    while w(a, len(lambdas)) <= k:
        j = len(lambdas)
        c = prod(j // b for b in a if j % b == 0)
        lambdas.append(j*lambdas[-1]/c)

    def value(row):
        u, y, *x = row
        p = tuple(e // b for b, e in zip(a, x))
        assert all((e-y) % b == 0 for e, b in zip(x, a))
        assert u+w(a, y)+sum(p) == k
        if y >= len(lambdas):
            return 0
        v = lambdas[y]
        for b, power in zip(a, p):
            c = y // b
            if c < power:
                return 0
            v *= factorial(c)//factorial(c-power)
        return v
    return value


def direct(a):
    K, bound = profile(a)
    size = 0
    for k in range(K+1):
        test = detector(a, k) if k < K else None
        basis = {}
        for column in columns(a, k, bound):
            size += 1
            if test:
                assert sum(c*test(r) for r, c in column.items()) == 0
            v = solve_column(basis, column)
            if v:
                p = min(v)
                basis[p] = {r: c/v[p] for r, c in v.items()}
        target = (k, 0, *([0]*len(a)))
        if test:
            assert test(target) == 1
        assert (not solve_column(basis, {target: 1})) == (k == K), (a, k)
    return size


def fixed_sectors(p, h, ncomp):
    # For a Euclidean triple, compare HH_3 and the two kinds of nontrivial
    # sectors with the disk calculation of cyclic.tex (ncomp=#components).
    a = (*p, max(p)*h)
    L = lcm(*a)
    counts = Counter()
    for r in product(*(range(b) for b in a)):
        if sum(q*(L//b) for q, b in zip(r, a)) % L == 0:
            counts[tuple(i for i, v in enumerate(r) if v)] += 1
    result = Counter()
    for j in range(6*L+1):
        J = tuple(i for i, b in enumerate(a) if j % b == 0)
        d = len(J)
        if j == 0 or d >= 2:
            if w(a, j) == 0:
                assert not any((j+1) % b == 0 for b in a)
                result["id"] += 1
        if j and J:
            for eps in (0, 1):
                if len(a)-d+eps-2*w(a, j) == 3:
                    result[eps] += counts[J]
    assert [result["id"], result[0], result[1]] == [h, 2*h-2, ncomp-1], (p, h, result)
    assert sum(result.values()) == 3*h+ncomp-3


if __name__ == "__main__":
    rows = [(2, 2, 5), (2, 3, 5), (3, 3, 3, 3), (2, 3, 6, 12),
            (2, 4, 4, 8), (3, 3, 3, 9), (4, 4, 4, 4, 4),
            (3, 3, 4, 12, 12), (2, 3, 9, 18, 18), (2, 3, 7, 41),
            (3, 4, 5, 5, 13), (3, 3, 9, 9, 9, 9), (3, 3, 6, 6, 6, 6)]
    for a in rows:
        K, bound = profile(a)
        print(f"{a}: K={K}, first negative={bound}, columns={direct(a)}")
    for p, ncomp in [((2, 3, 6), 9), ((2, 4, 4), 8), ((3, 3, 3), 7)]:
        for h in range(1, 13):
            fixed_sectors(p, h, ncomp)
    checked = 0
    for m in range(3, 7):
        for a in combinations_with_replacement(range(2, 13), m):
            L = lcm(*a)
            if sum(L // b for b in a) <= L:
                continue
            K, _ = profile(a)
            assert 1 <= K <= m-2
            assert (K == 1) == (sum(L//b for b in a[:3]) > L)
            t0 = min(lcm(b, c) for b, c in combinations(a, 2))
            assert w(a, t0-1) <= K
            checked += 1
    for s in range(3, 61):
        for c in (2, s):
            a = (3, 3) + (3*c,)*(s+1)
            assert profile(a) == (c+1, 3*c)
            assert w(a, 2) == 2
    print(f"Tested {checked} finite cases, 36 fixed-sector models and 58 pairs.")
