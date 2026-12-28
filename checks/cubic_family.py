"""Finite checks for the cubic family. No Floer or equivalence claims."""
from collections import Counter
from itertools import product
from sympy import eye, zeros, symbols, expand

letters = list(product(range(3), repeat=4))  # e3, e1-e3, e4, e5


def translate(label, j):
    return tuple((x + (i == j)) % 3 for i, x in enumerate(label))


for l in letters:
    for j in (2, 3):
        q = translate(l, j)
        assert q[0] == l[0] and translate(translate(q, j), j) == l
    assert translate(translate(l, 2), 3) == translate(translate(l, 3), 2)

# On forgetting H there are 9 copies of each eigenpair.
supports = Counter((p[2] != q[2], p[3] != q[3]) for p in letters for q in letters)
assert list(map(supports.get, product([False, True], repeat=2))) == [729, 1458, 1458, 2916]


def wedge(j):
    m = zeros(32)
    for mask in range(32):
        if not mask & (1 << j):
            m[mask | (1 << j), mask] = (-1) ** bin(mask % (1 << j)).count("1")
    return m


a, b, c, z, v, Z, V = symbols("a b c z v Z V")
# One simultaneous eigenspace, absorbing its two eigenvalues into Z,V.
u = [a, b, c, z - Z, v - V]
w = [a**2 - b*c*z*v, b**2, c**2, 0, 0]
d = sum((u[i]*wedge(i).T + w[i]*wedge(i) for i in range(5)), zeros(32))
assert (d*d).applyfunc(expand) == (a**3 + b**3 + c**3 - a*b*c*z*v)*eye(32)
for j, t, T in [(3, z, Z), (4, v, V)]:
    e = wedge(j)
    assert (d*e + e*d).applyfunc(expand) == (t - T)*eye(32)
    variation = t**2*e
    bounding = -T*e.T
    obstruction = variation*bounding + bounding*variation
    homotopy = -T*(t + T)*e
    assert (obstruction + T**3*eye(32) - d*homotopy - homotopy*d).applyfunc(expand) == zeros(32)
print("81 labels, 6561 ordered eigenpairs, Koszul square and both first variations OK")
