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

# Mixed curvature cost and external cut-offs in the preferred-point model.
delta = Q(1, 1000)
for d0, p0 in product(range(1, 21), range(5)):
    if d0-1+p0 == 0:
        continue
    assert (d0+1)*delta/10 < delta*(d0-1+p0)
    for d1, p1 in product(range(1, 21), range(5)):
        assert (d0-1+p0)+(d1-1+p1) == (d0+d1-1)-1+(p0+p1)

# Check all diagonal rephasings, including the wrap from exponent 2 to 0.
for i, j in product(range(3), repeat=2):
    phase = {l: (i*l[2]+j*l[3]) % 3 for l in letters}
    for l in letters:
        assert (phase[translate(l, 2)]-phase[l]) % 3 == i
        assert (phase[translate(l, 3)]-phase[l]) % 3 == j
# Closed insertion words of zero winding, evaluated by actual sheet shifts.
closed = set()
origin = (0, 0, 0, 0)
row = origin
for i in range(41):
    l = row
    for j in range(41):
        if l == origin and i-j == 0:
            closed.add((i, j))
        l = translate(l, 3)
    row = translate(row, 2)
assert closed == {(3*n, 3*n) for n in range(14)}
print("mixed gluing costs, rephasing and closed weight-zero words OK")

# Each simple root in the U=1 chart goes to one of the three factors.
counts = Counter((u.count(0)-1, u.count(1)-1) for u in product(range(3), repeat=3))
assert sum(counts.values()) == 27 and len(counts) == 10
assert {e for e in counts if counts[e] == 1} == {(-1, -1), (2, -1), (-1, 2)}
print("cubic torus: 27 allocations, 10 exponents, 3 singleton vertices OK")

# Partition the outer and inner words and distribute two auxiliary points.
for outer, inner, p in product(range(1, 10), range(9), range(3)):
    budget = outer + inner + 1 + 2
    for left in range(outer):
        for right in range(outer-left):
            c = 1 + left + right
            for start in range(inner+1):
                for stop in range(start, inner+1):
                    delta_in = c + stop - start
                    eval_in = 2 + (outer-c) + start + (inner-stop)
                    assert delta_in + p + eval_in - 1 + (2-p) == budget
                    assert delta_in + 2 < 10*(delta_in + p)
                    assert eval_in + 1 < 10*(eval_in - 1 + (2-p))
    assert outer + p + inner + 1 + (2-p) == budget
print("thin and long annulus budget samples OK (no analytic gluing test)")

# Levelled words: test ALL cuts, including empty sides and p=0.
from itertools import combinations
P, Qright = 6, 8
T = P + Qright
cuts = 0
for length in range(1, 10):
    for seq in combinations(range(-4, 5), length):
        weights = [j-i for i, j in zip(seq, seq[1:])]
        x, y = P+seq[0], Qright-seq[-1]
        assert x > 0 and y > 0 and x+y+sum(weights) == T
        for h in range(length):
            for j in range(h, length):
                left, right = sum(weights[:h]), sum(weights[j:])
                assert (x+left, y+right) == (P+seq[h], Qright-seq[j])
                top = T+seq[h]-seq[j]
                assert top+sum(weights[h:j]) == T
                for q in (0, 1):
                    for w in range(1, x+y+1-q):
                        for consumed in range(q+1):
                            assert w+left+right+consumed+(q-consumed) <= top
                cuts += 1
print("fixed-weight splits and truncations OK:", cuts, "cuts")

# Direct determinant for the root bubble, at smoothing parameter 1.
# Columns: outward normal, residual positions, old moduli, free bubble points.
# Rows: insertion positions in boundary order, then old moduli.
def root_sign(a, c, d, n):
    r = a+c
    xs = [Q(-a+i, a) for i in range(a)] + [Q(i+1) for i in range(c)]
    rows = list(range(a))+list(range(a+d, r+d))
    mat = zeros(r+d+n)
    for t, (row_index, x) in enumerate(zip(rows, xs)):
        mat[row_index, 0] = 1/x  # z=-epsilon/x
        if t:
            mat[row_index, n+d+t] = 1/(x*x)
    for i in range(d):
        mat[a+i, 1+i] = 1
    for i in range(n):
        mat[r+d+i, 1+d+i] = 1
    return (-1 if mat.det() < 0 else 1) * (-1)**max(0, a-1)


def triangular(x):
    return x*(x+1)//2


for a, c, d, n in product(range(5), range(5), range(4), (1, 2)):
    r, k = a+c, a+c+d
    if not r:
        continue
    domain = c*d+a+(r-1)*(n+d)
    assert root_sign(a, c, d, n) == (-1)**domain
    for m in (0, 1):
        inputs = a*d+r*(n+d)+a*m
        twist = triangular(k)+triangular(d)+triangular(r)+c+(a+1)*m
        assert (domain+inputs+twist-n-k-m) % 2 == 0
for a, c, j in product(range(8), range(8), range(2, 10)):
    r, k = a+c, a+c+j
    domain = a+(j-2)*(a+1)
    twist = triangular(k)+triangular(j)+triangular(r+1)+a+1
    assert (domain+c*(j-2)+twist-k) % 2 == 0
print("root Jacobians and sign parities OK (no determinant-line or gluing test)")
