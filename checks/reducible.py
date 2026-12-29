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


# Action on (class of O_C, class of a point), in that order.
twist = sp.diag(-1, 1)
rotate = sp.Matrix([[-1, 0], [1, 1]])
tensor = sp.Matrix([[1, 0], [1, 1]])
assert rotate**2 == sp.eye(2)
assert twist*tensor == rotate
assert tensor * sp.Matrix([1, -1]) == sp.Matrix([1, 0])

# Square conic discriminant and the affine equation of the small resolution.
alpha, beta, u, v, e = sp.symbols("alpha beta u v e")
disc = sp.discriminant((1-s*y)*(1-y)+e, y)
assert sp.expand(disc - ((s-1)**2 - 4*e*s)) == 0
assert sp.factor(sp.discriminant(disc, s)) == 16*e*(e+1)
b, c, r, w = alpha*u, beta*v, alpha*v, beta*u
assert sp.expand(b*c-r*w) == 0

# Transverse singularities and the z=0 divisor in the deformation ring.
for m in (2, 3):
    assert sp.expand(((z*x)*(z*u)-(z*y)**m)/z**2 - (x*u-z**(m-2)*y**m)) == 0
    f = x*u-z**(m-2)*y**m
    jac = sp.groebner([f] + [sp.diff(f, q) for q in (x, u, y, z)], x, u, y, z)
    assert [jac.reduce(q)[1] for q in (x, u, y**m)] == [0]*3
    assert jac.reduce(z)[1] == z
    assert (sp.Poly(f.subs(z, 0), x, u, y).is_irreducible == (m == 2))
for rows, order in [(((2, 0), (0, 1)), 2), (((-2, -4), (1, 0)), 4)]:
    indices = smith_normal_form(sp.Matrix(rows), domain=sp.ZZ).diagonal()
    assert [abs(q) for q in indices] == [1, order]


def pw_table(dimension, terms):
    """Keys are powers of u,t,w,p for a semismall affinization."""
    return {(i, s, 2*i-s, dimension-s): v for (s, i), v in terms.items() if v}


def compare(dimension, left, right):
    lhs = pw_table(dimension, left)
    rhs = pw_table(dimension, right)
    assert rhs == {(dimension-i, dimension+s-2*i, h, j): value
                   for (i, s, j, h), value in lhs.items()}


def three(b11, b21, b22, b32):
    return {(0, 0): 1, (3, 3): 1, (1, 1): b11, (2, 1): b21,
            (2, 2): b22, (3, 2): b32}


compare(1, {(0, 0): 1, (1, 1): 1}, {(0, 0): 1, (1, 1): 1})
for m, n, rank in ((1, 0, 1), (2, 0, 1), (1, 1, 2)):
    surface = {(0, 0): 1, (2, 2): 1, (1, 1): 2-rank, (2, 1): m+n-rank}
    compare(2, surface, surface)
for m, n, rank, b11, b21, b32 in (
        (2, 0, 1, 1, 0, 0), (2, 1, 2, 0, 0, 0), (2, 2, 2, 0, 1, 0),
        (2, 1, 2, 0, 0, 0), (3, 1, 2, 0, 0, 1)):
    H, ell = 2-rank, m+n-rank
    compare(3, three(1+b11, b21, H, ell+b32), three(H, ell+m-2, 1+H, ell-m+1))
compare(3, three(2, 0, 1, 1), three(1, 1, 2, 0))
print("Square, divisor classes and four-variable P=W coefficients checked.")

# Meridians in the four-punctured curve of the square conic, in the
# order 0, 1, 1-a. The matched real sphere bounds the last two points.
a = sp.Symbol("a")
ysq = (1-a-x)/(1-x)
winding = sp.Matrix([[sp.residue(sp.diff(t, x)/t, x, p)
                      for p in (0, 1, 1-a)] for t in (x, ysq)])
assert winding == sp.Matrix([[1, 0, 0], [0, -1, 1]])
assert winding.nullspace() == [sp.Matrix([0, 1, 1])]
# Angular average of (1+z)^(-1)(1+conjugate(z))^(-1), |z|^2 = t.
terms = 24
average = sum((-1)**(2*i)*x**i for i in range(terms))
assert sp.integrate(-average, (x, 0, a)) == sp.log(1-a).series(a, 0, terms+1).removeO()
print("Meridians and 24 terms of the real sphere period checked.")
