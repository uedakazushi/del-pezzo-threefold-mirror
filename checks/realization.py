"""Check the vertical divisors, inside/outside assignments and power laws.

No symbolic equation for the disk counts is used as an input.  A choice of
one irreducible component over each preimage is recorded by its valuations.
We compare the result in the stated bases with the fixed Laurent polynomials,
and the moments with the independent Fano formulae.  This does not check
regularity, compactness or Floer signs.
"""
from collections import Counter
from itertools import product
from math import comb, factorial, gcd

import sympy as sp
from sympy.matrices.normalforms import hermite_normal_form

from periods import torus, moments, quantum


O, S, T = (0, 0), (1, 0), (0, 1)
triangle, seg_s, seg_t = [O, S, T], [O, S], [O, T]
# columns: d', rho, p, pole orders at V=0, vertical valuations, count.
data = [
    (1, 1, 1, (-1, -2), [triangle]*6, 7),
    (2, 1, 1, (-1, -1), [triangle]*4, 5),
    (3, 1, 1, (-1, -1), [triangle]*3, 4),
    (4, 1, 1, (-1, -1), [seg_s, seg_s, seg_t, seg_t], 9),
    (5, 1, 1, (-1, -1), [seg_s, seg_t, triangle], 8),
    (6, 2, 1, O, [seg_s, seg_t, [O, (-1, -1)]], 8),
    (6, 3, 1, O, [[O, S, (1, 1)], [O, (-1, 0), (-1, -1)]], 4),
    (7, 2, 1, O, [[O, (-1, -1)], [S, T, O]], 4),
    (8, 1, 1, O, [[O, (-1, -1)], [S, T]], 4),
    (3, 1, 3, (-1, -1), [triangle], 2),
    (4, 1, 2, (-1, -1), [seg_s, seg_t], 4),
]


def assignments(origin, fibres):
    """Multiplicity of every boundary winding, before signs."""
    return Counter((origin[0] + sum(x for x, _ in choices),
                    origin[1] + sum(y for _, y in choices))
                   for choices in product(*fibres))


def multiply(f, g):
    ans = Counter()
    for (a, b), c in f.items():
        for (x, y), z in g.items():
            ans[a+x, b+y] += c*z
    return ans


def normal(f):
    i = min(x for x, y in f)
    j = min(y for x, y in f)
    return tuple(sorted((x-i, y-j, c) for (x, y), c in f.items()))


def check(d, rho, p, pole, fibres, expected):
    pairs = set()
    ref = torus(d, rho)
    for inside in product([0, 1], repeat=len(fibres)):
        s = assignments(O, [f for f, i in zip(fibres, inside) if i])
        t = assignments(pole, [f for f, i in zip(fibres, inside) if not i]*p)
        phi = t
        for _ in range(p):
            phi = multiply(s, phi)
        assert phi == ref
        pairs.add((normal(s), normal(t)))
        mat = sp.Matrix([(a, b, 1) for a, b in s] +
                        [(a, b, -p) for a, b in t]).T
        assert hermite_normal_form(mat) == sp.eye(3)
        differences = mat - mat[:, 0]*sp.ones(1, mat.cols)
        period = abs(hermite_normal_form(differences).det())
        assert period == (4 if d == 8 else p+1)
    assert len(pairs) == expected
    for j, ct in enumerate(moments(ref, 8)):
        coefficient = ct*comb((p+1)*j, j)
        if p == 1:
            assert coefficient == quantum(d, rho, j)
        elif p == 2:
            assert coefficient == factorial(3*j)*factorial(2*j)//factorial(j)**5
        else:
            assert coefficient == factorial(4*j)//factorial(j)**4
    print((d, rho, p), 'loops', 2**len(fibres), 'distinct ordered splits', len(pairs))
    return len(pairs)


def check_cones():
    for p in (2, 3):
        for h in range(1, 65):
            g = gcd(h, p)
            # (tau^u*l^v) pulls back to x^(pu+hv) y^u.
            assert gcd(p//g, h//g) == 1
            for m in range(8):
                # Test on the primitive rays and the fundamental parallelogram.
                rays = [(0, 1), (h//g, -p//g)]
                generators = rays + [(i, -(p*i//h)) for i in range(1, h//g)]
                for a in range(-1, h*m//p+2):
                    assert (all(m*u+a*v >= 0 for u, v in generators)
                            == (0 <= p*a <= h*m))
    print('Two valuation cones, cover degree 1..64 and multiplicity 0..7 checked.')


if __name__ == "__main__":
    counts = [check(*row) for row in data]
    assert sum(counts[:9]) == 53 and sum(counts[9:]) == 6
    check_cones()
