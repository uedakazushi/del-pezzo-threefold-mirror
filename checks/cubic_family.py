"""Finite checks for the cubic family. No Floer or equivalence claims."""
from collections import Counter
from fractions import Fraction as Q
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

# Ordered double points downstairs have the 30 nonconstant indicator vectors.
# Values refer to differences of primitives before the <1/100 error.
actions = {}
for subset in product(range(2), repeat=5):
    if len(set(subset)) < 2:
        continue
    displacement = tuple((d - subset[2]) % 3 for d in subset)
    assert displacement not in actions
    m, n = sum(subset[:3]), sum(subset[3:])
    actions[displacement] = Q(n, 10) - Q(m, 15)
assert len(actions) == 30
assert all(actions[tuple(-i % 3 for i in w)] == -v for w, v in actions.items())
noise, loss = Q(1, 100), Q(1, 200)
special = [(0, 0, 0, 1, 0), (0, 0, 0, 0, 1)]
per_input = min(actions[w] for w in special) - noise - loss
assert per_input == Q(17, 200)
assert max(actions.values()) + noise < 3*per_input
assert [w for w, v in actions.items() if v + noise >= 2*per_input] == [(0, 0, 0, 1, 1)]
assert per_input - loss == Q(2, 25)
# Independent check of the arity budgets on gluing along ordinary and functor inputs.
for d, e in product(range(1, 51), range(2, 51)):
    assert (2*d - 1) + e - 1 <= 2*(d+e-1) - 1
    assert e - 1 + e*(2*d - 1) == 2*(e*d) - 1
print("30 action differences on 81 sheets, strict bounds and arity samples OK")
