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

# The two sides of the bar in Proposition 9.4 are independent.
chains = [v for length in range(1, 6)
          for v in combinations(range(-2, 3), length)]
pairs = 0
for i, j in product(chains, repeat=2):
    P, Qr = 4, 5
    top = P+Qr+i[0]-j[-1]
    for h, l in product(i, j):
        left, right = h-i[0], j[-1]-l
        assert (P+i[0]+left, Qr-j[-1]+right) == (P+h, Qr-l)
        assert top+left+right == P+Qr+h-l
        for q in (0, 1):
            for w in range(1, top+1-q):
                for used in range(q+1):
                    assert w+used+left+right+(q-used) <= P+Qr+h-l
        # Independent small weights for testing constructibility by restriction.
        assert (3+h+i[-1]-h, 3-l+l-j[0]) == (3+i[-1], 3-j[0])
        pairs += 1
print("independent two-sided cuts OK:", pairs)


# Determinant-line parity tests. Use the ordered words for each vertex
# separately. The chosen orientations of the moduli spaces are inputs.
def multi(v):
    return sum(j*x for j, x in enumerate(v, 1))


def oc(M, v):
    return len(v)*M+multi(v)


def move(src, dst, deg):
    return sum(deg[u]*deg[v] for i, u in enumerate(src)
               for v in src[i+1:] if dst.index(u) > dst.index(v))


words = [w for i in range(3) for w in product((0, 1), repeat=i)]
for x, y, w, M, L, h in product(words, words, words, range(2), range(2), range(2)):
    r, s, t = map(len, (x, y, w))
    X, Y, W = map(sum, (x, y, w))
    R = (r+s+h+X+M+Y+L) % 2
    deg = dict(x=X, y=Y, w=W, m=M, l=L, r=R, z=h)
    cyc = (X+r)*(M+Y+W+s+t)
    raw = oc(M, x+w+y)
    bubble = multi(y+(M,)+x)+oc(M+X+Y+1-r-s, w)
    inputs = move("mywx", "xmyw", deg)
    bar = cyc+W+t+1+Y+s
    main = s*(r+t)+r+1+inputs+raw+bubble+bar+t
    assert (main-(X+M+Y+W+r+s+t)) % 2 == 0

    split = multi(y)+s*M+multi(x)+s*X
    triangle = multi((L,)+w+(R,))
    inputs = move("mywxz", "xmyzw", deg)+move("lrw", "rwl", deg)
    algebra = cyc+h*(W+t)+L*(R+W+t)+L+W+t
    thin = 1+s*(r+t)+t+inputs+raw+split+triangle+algebra
    assert thin % 2 == 1

for x, y, z, M in product(words, words, words, (0, 1)):
    if not z:
        continue
    j, a, c = len(z), len(x), len(y)
    v = x+z+y
    twists = oc(M, v)+multi(z)+oc(M, x+(sum(z)+2-j,)+y)
    domain = a+1+(j-2)*(a+2)
    inputs = (j-2)*(M+sum(y))
    assert (domain+inputs+twists+sum(x)+a+a+c+1-M-sum(v)-len(v)) % 2 == 0

for n, a, d, m, y in product(range(2), range(5), range(4), range(2), range(2)):
    k = a+d
    I = n+m+y
    deg = dict(b=a, i=I, u=y, j=a-1, p=n+d)
    first = move("bi", "ib", deg)+move("ub", "bu", deg)
    second = move("bpu", "pub", deg)+move("uj", "ju", deg)
    dom1 = a+(a-1)*(n+d)
    dom2 = a*d+(a-1)*(n+d)
    tw = triangular(k)+triangular(d)+triangular(a)
    diff1 = dom1+first+tw+(a+1)*m
    diff2 = dom2+second+tw+a+m
    assert (diff1-(I+k+y)) % 2 == 0
    assert (diff2-(I+k)) % 2 == 0
print("outer faces, thin end and both output differentials OK (parities only)")

# The transposed monomials and coordinate change in Section 4.
from sympy import Matrix, kronecker_product
exponents = Matrix([[3, 0, 0, 3], [0, 3, 0, 3],
                    [0, 0, 3, 3], [0, 0, 0, 3]])
assert exponents.det() == 81
assert exponents * Matrix([0, 0, 0, 1]) == Matrix([3]*4)
assert exponents.T * Matrix([1, 1, 1, -2]) == Matrix([3]*4)
a, b, c, z, v = symbols("a b c z v")
dual = sum(a**i * b**j * c**k * z**l for i, j, k, l in exponents.T.tolist())
u0 = symbols("u0")
F = a**3 + b**3 + c**3 - a*b*c*z*v
assert expand(F.subs(v, -u0-(a*b*c*z)**2) - dual - u0*a*b*c*z) == 0
for g in letters:
    assert (2*sum(g)+sum(g)) % 3 == 0

# Fibre lengths on the open stratum, axes and origin. For each test value 0 or 1
# use multiplication on the full length-nine fibre, not just the reduced roots.
def companion(p):
    return Matrix([[0, 0, p], [1, 0, 0], [0, 1, 0]])


for x0, y0 in product((0, 1), repeat=2):
    L = kronecker_product(companion(x0), eye(3))
    R = kronecker_product(eye(3), companion(y0))
    assert L*R == R*L
    assert L**3 == x0*eye(9) and R**3 == y0*eye(9)
    for i, j in product(range(4), repeat=2):
        expected = (3 if x0 else 3-i)*(3 if y0 else 3-j)
        assert (L**i * R**j).rank() == expected
print("transpose, potential change and length-nine fibre actions OK")

# Compare both nodes at once; the distinguished input is external.
# D,E = old domain lines, I = old coproduct input including lambda.
two_nodes = 0
for a,b,c,q,t,L,R,W in product(range(4),range(4),range(4),range(2),range(2),range(2),range(2),range(2)):
    k = a+b+c
    I, U = q+L+R, L+R+W
    deg = dict(a=a,b=b,c=c,z=1,d=q,e=t,i=I,l=L,r=R,w=W)
    # Normal first; split insertion positions. The change of the two
    # fixed evaluation points is encoded by moving its last c positions.
    dom = move('abczde','zbdaec',deg)
    inp = move('cbaiw','bicaw',deg)+move('lrcaw','calrw',deg)+move('carwl','crwla',deg)
    # Both discs use the same sign as before for uninvolved inputs.
    # For even t use two slots, for odd t one. This realizes both
    # total parities W, including the even case with nonzero W.
    ev0 = (L, W) + (0,)*(1-t) + (R,)
    twist = triangular(k)+triangular(b)+multi(ev0)+multi((1,)*a+ev0+(1,)*c)
    assert (dom+inp+twist-k) % 2 == 0
    two_nodes += 1
print("two-node gluing, all three insertion blocks OK (parities only):", two_nodes)

# Boundary matching uses ev_- - ev_+ with its target first. Compare the
# interpolation with the complex orientation in alternating real coordinates.
for h in range(1, 7):
    basis = list(range(h))
    normal = list(range(h, 2*h))
    complex_order = [i for pair in zip(basis, normal) for i in pair]
    assert move(normal + basis, complex_order, [1]*(2*h)) == h*(h+1)//2
    for s in [0, Q(1, 2), 1]:
        I = eye(h)
        mat = (s*I).row_join(I).col_join(I.row_join(zeros(h)))
        assert mat.det() == (-1)**h
        assert I.row_join(-s*I)*mat == zeros(h).row_join(I)

# Stabilization B, image I, cokernel C. Moving I^dual through I and C^dual
# gives the same parity as the exact triple followed by right evaluation.
for b, extra in product(range(6), repeat=2):
    for c in range(b+1):
        i = b-c
        assert (b*c + b - i*(i+c)) % 2 == 0
        assert ((i+extra)*(i+extra+c) + extra*c - i*(i+c) - extra) % 2 == 0
for h, k, extra in product(range(6), repeat=3):
    assert (h*(k+extra) + h*extra - h*k) % 2 == 0
print("boundary matching, complex order and stabilization parities OK")

# Singular base S=k[t,e]/(e^2) and closed support e=0 in Theorem 2.9.
# Over k[t] the Koszul differential is multiplication by e. The quotient
# alone is not S-perfect. Check both reduced and derived fibre ranks.
eps = Matrix([[0, 0], [1, 0]])
assert eps**2 == zeros(2) and eps.rank() == 1
assert eps.nullspace() == eps.columnspace()
assert eps*Matrix([0, 1]) == zeros(2, 1)
projection = Matrix([[1, 0]])
assert projection*eps == zeros(1, 2)
assert 2 - eps.rank() == 1  # H^-1 and H^0 each free of rank one over k[t].
# At a non-rational closed point, two conjugate eigenvalues give one support.
C = Matrix([[0, -1], [1, 0]])
assert (C*C + eye(2)).is_zero_matrix and C.charpoly().all_coeffs() == [1, 0, 1]
print("singular support and a degree-two closed point OK")
