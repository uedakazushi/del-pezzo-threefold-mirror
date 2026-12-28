"""Checks for the torus charts, using exact integer and rational arithmetic.

For each row, consider all factorizations in the chosen two-variable
chart, modulo units, with the two factors ordered.  These are candidates
for disk potentials. Their Lagrangian realizability is not assumed.
"""
from itertools import combinations, product
from math import comb

import sympy as sp
from sympy.matrices.normalforms import hermite_normal_form

from fibres import OTHERS, intersections
from numerics import table
from pencils import x, y
from periods import torus


def correction_bound(d, rho):
    intersection, _ = intersections(d, rho)
    multiplicity = intersection.nullspace()[0]
    multiplicity /= min(multiplicity)
    simple = [i for i, a in enumerate(multiplicity) if a == 1]
    maxima = set()
    for identity in simple:
        # The identity component is the one meeting the zero section.
        keep = [i for i in range(intersection.rows) if i != identity]
        inverse = -intersection.extract(keep, keep).inv()
        maxima.add(max([0] + [inverse[j, j] for j, i in enumerate(keep)
                               if i in simple]))
    assert len(maxima) == 1
    bound = maxima.pop()
    for n in OTHERS[d, rho]:
        # All the remaining fibres are multiplicative.
        bound += max(sp.Rational(j*(n-j), n) for j in range(n))
    assert bound < 2
    return bound


def dual_vertices(support):
    vertices = set()
    for (a, b), (c, e) in combinations(support, 2):
        det = a*e - b*c
        if det == 0:
            continue
        u = sp.Rational(b-e, det)
        v = sp.Rational(c-a, det)
        if all(i*u + j*v >= -1 for i, j in support):
            vertices.add((u, v))
    assert len(vertices) >= 3
    return vertices


def potential_splits(p):
    shift = min(a for a, _ in p), min(b for _, b in p)
    polynomial = sp.Poly(sum(c*x**(a-shift[0])*y**(b-shift[1])
                             for (a, b), c in p.items()), x, y)
    scale, factors = sp.factor_list(polynomial)
    for exponents in product(*(range(r+1) for _, r in factors)):
        upper = sp.Poly(1, x, y)
        lower = sp.Poly(scale, x, y)
        for (factor, r), i in zip(factors, exponents):
            upper *= factor**i
            lower *= factor**(r-i)
        assert upper * lower == polynomial
        yield ([(a, b, 1) for a, b in upper.monoms()] +
               [(a+shift[0], b+shift[1], -1) for a, b in lower.monoms()])


def check(d, rho):
    p = torus(d, rho)
    bound = correction_bound(d, rho)
    vertices = dual_vertices(p)
    # Count the integral slices of k Delta^* for all k up to 16.
    max_k = 16
    radius = int(sp.ceiling(2*max_k * max(abs(a) for v in vertices for a in v)))
    weight = [-min(i*a + j*b for i, j in p)
              for a, b in product(range(-radius, radius+1), repeat=2)]
    assert min(weight) == 0 and weight.count(0) == 1
    for k in range(max_k+1):
        count = sum(max(2*k+1-r, 0) for r in weight)
        assert count == 2*k+1 + d*comb(2*k+2, 3)

    splits = 0
    for points in potential_splits(p):
        matrix = sp.Matrix(points).T
        assert hermite_normal_form(matrix) == sp.eye(3)
        differences = matrix - matrix[:, 0]*sp.ones(1, matrix.cols)
        period = abs(hermite_normal_form(differences).det())
        assert period == (4 if d == 8 else 2)
        splits += 1
    print((d, rho), 'max finite correction =', bound,
          'ordered splittings =', splits, 'period =', period)
    return bound, splits


if __name__ == "__main__":
    cases = [check(d, rho) for d, rho, *_ in table()]
    assert [a for a, _ in cases] == [sp.Rational(i, j) for i, j in [
        (0, 1), (3, 2), (4, 3), (5, 4), (6, 5),
        (7, 6), (7, 6), (1, 2), (1, 2)]]
    assert [b for _, b in cases] == [7, 5, 4, 9, 8, 8, 4, 4, 4]
