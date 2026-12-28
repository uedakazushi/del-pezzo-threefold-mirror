"""Check the component list, log Chern numbers and units for reducible cuts.

All variables have Chow degree 1. For -K=sum(D_i), the integral of c_3
of the logarithmic tangent bundle is the Euler number of the open set.
"""

import itertools
import sympy as sp
from sympy.matrices.normalforms import smith_normal_form


x, y, z = sp.symbols("x y z")
# Each tuple specifies the Picard basis, c_2, e(Z), integration on cubics
# and the irreducible component classes in each group.
data = {
    "8": ((x,), 6*x**2, 4, {x**3: 1},
          {"A": (2*x,), "B": (x, x)}),
    "7": ((x, y), 6*x**2, 6, {x**3: 1, y**3: 1},
          {"A": (2*x-y,), "B": (x, x-y),
           "C": (y, 2*x-2*y), "D": (y, x-y, x-y)}),
    "6p": ((x, y, z), 4*(x*y+y*z+z*x), 8, {x*y*z: 1},
           {"A": (x+y+z,), "B": (x, y+z), "b": (y, x+z), "C": (x, y, z)}),
    "6f": ((x, y), x**2+5*x*y+y**2, 6, {x**2*y: 1, x*y**2: 1},
           {"A": (x+y,), "B": (x, y)}),
}

expected = {
    "8": {"AB": (2, 2), "BB": (0, 3)},
    "7": {"AB": (2, 1), "AC": (2, 1), "AD": (2, 2),
          "BB": (0, 2), "BC": (0, 2), "BD": (0, 3)},
    "6p": {"AB": (2, 1), "AC": (2, 1), "BB": (0, 2),
           "Bb": (0, 1), "BC": (0, 2), "CC": (0, 3)},
    "6f": {"AB": (4, 1), "BB": (2, 2)},
}


def open_invariants(key, pair):
    basis, c2, euler, top, types = data[key]
    a, b = (types[c] for c in pair)
    assert sum(a) == sum(b) == sum(types["A"])
    divisors = a + b
    # c(TZ) = c(TZ(-log D)) product (1 + D_i), c_1(log)=0.
    e1, e2, e3 = (sum(sp.prod(choice) for choice in
                      itertools.combinations(divisors, k)) for k in (1, 2, 3))
    cubic = sp.Poly((c2 - e2)*e1 + e3, *basis)
    negative_euler = sum(cubic.coeff_monomial(t)*d for t, d in top.items()) - euler
    rel = sp.Matrix([[D.coeff(L) for D in divisors] for L in basis])
    units = len(divisors) - rel.rank()
    elementary = smith_normal_form(rel, domain=sp.ZZ).diagonal()
    torsion = [abs(v) for v in elementary if abs(v) > 1]
    assert torsion == ([2] if (key, pair) == ("7", "AC") else [])
    return negative_euler, units


for key, cases in expected.items():
    for pair, invariants in cases.items():
        result = open_invariants(key, pair)
        assert result == invariants, (key, pair, result, invariants)
        print(f"{key:2s} {pair}  -e = {result[0]}, rank units = {result[1]}")

# A concrete rational function of degree 3 with the three prescribed poles.
t, s = sp.symbols("t s")
q = t + 2/t + 3/(t-1)
disc = sp.Poly(sp.discriminant(sp.cancel(t*(t-1)*(q-s)), t), s)
assert disc.degree() == 4 and disc.is_sqf and disc.eval(0) != 0

# The root equation of the second pair with nonnegative generic lengths.
# a^2-ab+b^2 >= (a^2+b^2)/2 bounds a,b.
assert [(a, b) for a, b in itertools.product(range(2), repeat=2)
        if a*a - a*b + b*b == 1 and -2*a+b == 1] == [(0, 1)]
print("16 component pairs, simple branching, A2 root check passed.")
