"""Derivatives of the three marked pencils. Run from the repository root."""
from itertools import permutations, product as cartesian
from math import gcd

import sympy as sp

s, r, t, q, p = sp.symbols("s r t q p")
flag = (1 + s) * (1 + r) * (1 + q * s * r)
product = (1 + s + s * r) * (1 + q * r + p * s * r)
seven = (1 + s + r) * (1 + q * s * r)
origin = {q: 1, p: 1}
hexagon = [(-1, -1), (0, -1), (1, 0), (1, 1), (0, 1), (-1, 0)]
pentagon = [v for v in hexagon if v != (1, 1)]


def boundary(poly, vertices):
    support = {(i - 1, j - 1): a for (i, j), a in sp.Poly(poly, s, r).terms()}
    assert set(support) == set(vertices + [(0, 0)])
    for u, v in zip(vertices, vertices[1:] + vertices[:1]):
        assert support[u].subs(origin) != 0
        assert gcd(v[0] - u[0], v[1] - u[1]) == 1


for expr in [flag, product]:
    boundary(expr, hexagon)
boundary(seven, pentagon)
assert sp.expand((product - flag).subs(origin) - s * r) == 0

# In the second pencil's zero fibre the two coordinates are equal.
z = sp.Symbol("z")
cyclo = sp.Poly(1 + z + z**2, z, domain=sp.QQ)
assert cyclo.is_irreducible


def value(expr, pair):
    v = sp.cancel(expr.subs({s: pair[0], r: pair[1], **origin}))
    a, b = v.as_numer_denom()
    a, b = (sp.Poly(poly, z, domain=sp.QQ) for poly in [a, b])
    return (a * sp.invert(b, cyclo)).rem(cyclo).as_expr()


def velocities(expr, points, params, target):
    f = -expr / (s * r)
    partial = [f.diff(v) for v in [s, r]]
    hess = sp.factor(sp.hessian(f, [s, r]).det())
    for point in points:
        assert value(f - target, point) == 0
        assert all(value(d, point) == 0 for d in partial)
        assert value(hess, point) != 0
    return sp.Matrix([[value(f.diff(v), point) for v in params] for point in points])


pair = [(z, z), (z**2, z**2)]
triple = [(-1, -1), (-1, 1), (1, -1)]
F = velocities(flag, pair, [q], 1)
P = velocities(product, triple, [q, p], -1)
assert F == sp.Matrix([-z, 1 + z])
assert sp.rem((F[0] - F[1])**2, cyclo.as_expr(), z) == -3
assert P == sp.Matrix([[1, -1], [-1, 1], [-1, -1]])
assert P.row_join(sp.ones(3, 1)).det() == 4
velocities(flag, triple, [q], 0)
velocities(product, pair, [q, p], 0)

def invariants(expr):
    A, B, C = sp.Poly(expr + t * s * r, r).all_coeffs()
    a, b, c, d, e = sp.Poly(B**2 - 4 * A * C, s).all_coeffs()
    I = sp.expand(12 * a * e - 3 * b * d + c**2)
    J = sp.expand(72 * a * c * e + 9 * b * c * d - 27 * a * d**2 - 27 * b**2 * e - 2 * c**3)
    return I, J, sp.expand(4 * I**3 - J**2)


# Binary quartic of the degree-seven family.
I, J, delta = invariants(seven)
assert sp.expand(delta.subs(q, 1) + 27 * 256 * t**2 * (t**3 + 2 * t**2 - 17 * t + 25)) == 0


def numerator(v):
    return sp.factor(2 * I * J.diff(v) - 3 * J * I.diff(v))


nt, nq = numerator(t), numerator(q)
assert sp.expand(nt + 3456 * q**4 * t * (2 * q - 7 * t + 8)) == 0
assert sp.expand(nq - 3456 * q**3 * t**2 * (5 * q - 4 * t + 4)) == 0
point = {q: 1, t: sp.Rational(10, 7)}
assert all(form.subs(point) != 0 for form in [I, J, delta, nq, nt.diff(t)])
assert nt.subs(point) == 0
print("Marked pencils: degree 6 velocity determinants squared -3, 16; degree 7 simple KS zero 10/7.")

# The two interior points in the wrapped divisor comparison.  This checks
# changes of coordinates and local degrees, not Fredholm regularity.
R, a, b, xi, eta, h = sp.symbols("R a b xi eta h", real=True)


def normalized(x):
    z = sp.I * (1 + sp.I * x) / (1 - sp.I * x)
    return (z * (1 + h**2) + 2 * h) / (1 - h**2)


assert sp.cancel(normalized(h) - sp.I) == 0
dist = sp.cancel(normalized(-h) - sp.I)
assert sp.cancel(dist - 4 * h / (1 - h**2)) == 0
assert sp.cancel(dist.diff(h) - 4 * (1 + h**2) / (1 - h**2)**2) == 0
mark = sp.Matrix([(R * a - 1) / b, a / b])
assert sp.cancel(mark.jacobian([a, b]).det() + 1 / b**3) == 0
inverse = {a: eta / (R * eta - xi), b: 1 / (R * eta - xi)}
assert all(sp.cancel(c) == 0 for c in mark.subs(inverse) - sp.Matrix([xi, eta]))
first_two = sp.Matrix([-xi / eta, (1 - xi) / eta])
assert sp.cancel(first_two.jacobian([xi, eta]).det() - eta**(-3)) == 0
u, v = sp.symbols("u v", real=True)
strip = sp.Matrix([-sp.exp(-sp.pi * u) * sp.cos(sp.pi * v),
                   sp.exp(-sp.pi * u) * sp.sin(sp.pi * v)])
assert sp.trigsimp(-strip[0] / strip[1] - sp.cot(sp.pi * v)) == 0
assert sp.trigsimp(strip.jacobian([u, v]).det() - sp.pi**2 * sp.exp(-2 * sp.pi * u)) == 0
assert sp.trigsimp(sp.cot(sp.pi * v).diff(v) + sp.pi / sp.sin(sp.pi * v)**2) == 0
print("Two interior points: Cayley normalization, corner degree, polygon and strip signs checked.")

# The two moving degree-six discriminants and their labelled branches.
IF, _, DF = invariants(flag)
IP, _, DP = invariants(product)
assert sp.expand(IF.subs(origin) - (t + 2) * (t**3 + 6*t**2 - 12*t + 8)) == 0
assert sp.expand(IP.subs(origin) - (t + 3) * (t**3 + 9*t**2 + 3*t + 3)) == 0
assert IF.subs({**origin, t: 1}) != 0 and IP.subs({**origin, t: -1}) != 0
U, V = sp.symbols("U V")
Fmoving = (t + 1 + q)**3 - 27*q*t
assert sp.expand(DF - 6912*q**3*t**3 * Fmoving) == 0
root_factors = sp.prod(t + (1 + U * w)**3 for w in [1, z, -1-z])
assert sp.rem(sp.expand(root_factors - Fmoving.subs(q, U**3)), 1 + z + z**2, z) == 0
root_factors = sp.prod(t + (1 + i*U + j*V)**2 for i, j in cartesian([1, -1], repeat=2))
assert sp.expand(DP.subs({p: U**2, q: V**2}) - 6912*U**4*V**4*t**2*root_factors) == 0

# Record the divisor-intersection weights before any choice of node labels.
e1, e2 = sp.symbols("e1 e2")
torus_flag = (1 + s)*(1 + r)*(1 + e1/(s*r))
torus_product = (1 + e1*s + e2*s*r)*(1 + r + s*r)/(s*r)
torus_seven = (1 + s + r)*(e1 + 1/(s*r))
assert sp.cancel(torus_seven - seven.subs(q, e1)/(s*r)) == 0
for (E0, E1), u, v in [((1, e1), s, r), ((e1, 1), 1/s, 1/r)]:
    reduced = flag.subs({q: E0/E1, s: u, r: v}, simultaneous=True)
    assert sp.cancel(torus_flag - E1*reduced/(u*v)) == 0
for data in permutations([(sp.Integer(1), sp.Integer(1)), (e1, s), (e2, s*r)]):
    (E0, z0), (E1, z1), (E2, z2) = data
    u, v = E1*z1/(E0*z0), E2*z2/(E1*z1)
    reduced = product.subs({q: E1/E2, p: E0/E2, s: u, r: v}, simultaneous=True)
    assert sp.cancel(torus_product - E2*reduced/(u*v)) == 0
    M = sp.Matrix([[sp.cancel(x * f.diff(x) / f) for x in (s, r)] for f in (u, v)])
    assert M.det() in (-1, 1)
print("Formal parameters: both factored discriminants and 2 + 6 + 1 labelled torus charts checked.")

# A lift of the q-derivative over a neighbourhood of the marked I_2 fibre.
# Here the coordinate w belongs to O(2) over the s-line.
A7, B7, C7 = sp.Poly(seven + t*s*r, r).all_coeffs()
assert A7 == q*s and sp.expand(B7 - (1 + (q+t)*s + q*s**2)) == 0 and C7 == 1+s
F7 = sp.expand(B7**2 - 4*A7*C7)
D7 = 2*q - 7*t + 8
v7 = t*(5*q - 4*t + 4)/(q*D7)
a7 = -3/(2*q*D7)
b7 = -(q - 5*t + 8)/(2*q*D7)
c7 = -1/(2*D7)
m7 = 3*(q-t)/(2*q*D7)
phi7, psi7 = a7+b7*s+c7*s**2, m7+2*c7*s
assert sp.cancel(F7.diff(q) + v7*F7.diff(t) + phi7*F7.diff(s) - 2*psi7*F7) == 0
assert sp.cancel(v7*nt + nq) == 0
assert sp.cancel((-phi7/s**2).subs(s,1/s) + a7*s**2 + b7*s + c7) == 0
assert sp.cancel((psi7 - 2*phi7/s).subs(s,1/s) - (m7-2*b7-2*a7*s)) == 0
p7 = v7.diff(t) + phi7.diff(s) - psi7
assert sp.cancel(p7 - 2*(3*q**2 + 3*q*t + 12*q - 2*t)/(q*D7**2)) == 0
p7 = sp.cancel(p7.subs(q, 1))
assert sp.cancel(p7 - 2*(t+15)/(10-7*t)**2) == 0
assert [p7.diff(t,i).subs(t,0)/sp.factorial(i) for i in range(3)] == [
    sp.Rational(3,10), sp.Rational(11,25), sp.Rational(469,1000)]
print("Degree seven: derivative of the volume form, checked at finite s and infinity; jets 3/10, 11/25.")

# A single incidence on the angle-decorated cylinder (cyclic.tex, Section 10).
# In parameter order (theta,tau), the two edges of the type B triangle
# run in opposite theta directions. The third edge is a full turn.
triangle = [(0, 0), (1, 1), (0, 1)]
assert sp.Matrix([[1, *x] for x in triangle]).det() == 1
edges = list(zip(triangle, triangle[1:] + triangle[:1]))
assert [b[0]-a[0] for a, b in edges] == [1, -1, 0]
assert edges[-1] == ((0, 1), (0, 0))
# (outward normal, height, angular position) in (tau, ell, theta) order.
assert sp.Matrix([[0, 0, 1], [0, 1, 0], [-1, 0, 0]]).det() == 1
S, T, rho, zeta = sp.symbols("S T rho zeta", real=True)
for anchor in [zeta, 1]:
    inverse = sp.Matrix([rho*S, anchor + rho*T])
    assert inverse.jacobian([S, T]).det() == rho**2
    assert sp.cancel((inverse[1] - anchor)/rho - T) == 0
assert sp.Matrix([rho*S, -rho*T]).jacobian([S, T]).det() == -rho**2
for order in range(2, 40):
    jet = (2*(t+15) * sum((i+1)*(7*t)**i / sp.Integer(10)**(i+2)
                          for i in range(order-1)))
    res = sp.rem(jet, t**(order-1), t)
    assert sp.rem(res*(10-7*t)**2 - 2*(t+15), t**(order-1), t) == 0
    assert (sp.degree(res, t) == 0) == (order == 2)
print("Incidence coordinates and degree-seven residues at cover orders 2 through 39 checked.")

# Group-invariant Lefschetz pencils in Section 11 of cyclic.tex.
cubic = z**3+z+1+t*(z**3+z**2+1)
matrix = sp.diag(-1, 0, 1) + t*sp.Matrix([[1, 1, 1], [1, 0, 2], [1, 2, -1]])
for f, degree in ((cubic, 4), (matrix.charpoly(z).as_expr(), 6)):
    disc = sp.Poly(sp.discriminant(f, z), t)
    assert disc.degree() == degree and disc.eval(0) and disc.is_sqf
a1, a2, a3, c, diff = sp.symbols("a1 a2 a3 c diff")
coords = [a1, a2, a3]
assert sp.hessian(a1*a2+a2*a3+a3*a1, coords).det() == 2
assert sp.hessian(-c*a1**2+diff*a2*a3, coords).det() == 2*c*diff**2
print("Invariant pencils: squarefree quartic and sextic, both local Hessians checked.")
