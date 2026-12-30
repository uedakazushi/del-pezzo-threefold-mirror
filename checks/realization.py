"""Check the vertical divisors, inside/outside assignments and power laws.

No symbolic equation for the disk counts is used as an input.  A choice of
one irreducible component over each preimage is recorded by its valuations.
We compare the result in the stated bases with the fixed Laurent polynomials,
and the moments with the independent Fano formulae.  This does not check
regularity, compactness or Floer signs.
"""
from collections import Counter
from itertools import permutations, product
from math import comb, factorial, gcd, prod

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


def check_twists():
    """Test common zeroes, incl. over F4, and the two strands in the annulus."""
    u = sp.Symbol('u')
    choices = [
        (0, 1, u, u**2, u**2+u+1),  # d=1,2,3
        (0, 2, -1, -1, u),
        (0, 1, -1, -1, u),          # d=5, d=6 flag
        (0, 1, u, u, u**2+u+1),    # d=6 product, transformed basis
        (0, 1, u, -1/u, u**2+u-1),
        (0, 1, 1, -1, u),
    ]
    selected = [choices[i] for i in (0, 0, 0, 1, 2, 2, 3, 4, 5)] + [choices[2]]
    for (i, j, s, t, rel), row in zip(selected, data[:9]+[data[10]]):
        for k in (i, j):
            val = sum(sp.sympify(s)**a*sp.sympify(t)**b for a, b in row[4][k])
            num, den = sp.fraction(sp.cancel(val))
            assert sp.rem(num, rel, u) == 0
            assert sp.gcd(den, rel, u) == 1
            assert sp.gcd(den, rel, u, modulus=2) == 1

    # Crossing levels b=(k-theta)/n for theta=1/4 and 3/4.
    # Follow the left branch down, then the right branch up.  The remaining
    # crossing at the top cap is positive in the angular direction.
    for n in range(1, 257):
        levels = [[4*k-a for k in range(1, n+1)] for a in (1, 3)]
        assert sorted(sum(levels, [])) == list(range(1, 4*n, 2))
        word = [1] + [-1]*n + [1]*n
        assert len(word) == 2*n+1 and sum(word) == 1
        assert sum(x != y for x, y in zip(word, word[1:]+word[:1])) == 2
    print('Common characters for 10 rows and crossing order for 1..256 twists checked.')


def mutation(f, v):
    """Substitute x=x'(1+y); divide negative slices without fractions."""
    i, j = v
    c, d = -j, i
    parts = {}
    for p in f:
        h = i*p[0]+j*p[1]
        parts.setdefault(h, []).append(p)
    result = {}
    for h, points in parts.items():
        a, b = min(points, key=lambda p: c*p[0]+d*p[1])
        row = {}
        for x, y in points:
            k = (x-a)//c if c else (y-b)//d
            assert k >= 0 and (x, y) == (a+k*c, b+k*d)
            row[k] = f[x, y]
        values = [row.get(k, 0) for k in range(max(row)+1)]
        for _ in range(abs(h)):
            if h < 0:
                for k in range(1, len(values)):
                    values[k] -= values[k-1]
                assert values.pop() == 0 and values
            else:
                values = [a0+b0 for a0, b0 in zip([0]+values, values+[0])]
        for k, coeff in enumerate(values):
            if coeff:
                result[a+k*c, b+k*d] = coeff
    return result


def check_two_equations():
    """Labelled cases in the one-edge theorem, including the second order."""
    from periods import WEIGHTS

    def disk(i, j, k, pole):
        # Pick p of the i zeros of C for a. From the j+kp simple
        # zeros of the second right side, pick r for b.
        return {(p+pole[0], r+pole[1]): comb(i, p)*comb(j+k*p, r)
                for p in range(i+1) for r in range(j+k*p+1)}

    def swap(f):
        return {(j, i): c for (i, j), c in f.items()}

    cases = Counter()
    pairs = Counter()
    mixed = Counter()
    expressions = set()
    for d in range(1, 5):
        weights = WEIGHTS.get(d, (1, 1, 1))
        for a, b, c in sorted(set(permutations(weights))):
            m = sum(weights) if d < 4 else 2
            if d < 4:
                base = assignments((-a, -b), [triangle]*m)
                rows = [('I', m, m-a, mutation(base, S)),
                        ('II', m-b, m, swap(mutation(swap(base), S)))]
            else:
                rows = [('III', 2, 2, torus(d, 1))]
            for label, first, second, expr in rows:
                deg_L = second-first+a
                assert deg_L == {'I': 0, 'II': m-c, 'III': 1}[label]
                assert min(first-a, second-b) > 0
                if label == 'I':
                    assert first-a == second and second-b == c
                if label == 'II':
                    assert second-b == first and first-a == c
                for k in range(second//a+1):
                    if k:
                        expr = mutation(expr, S)
                    nu = second-k*a
                    assert min(nu, deg_L) >= 0 and nu+k*a == second
                    assert deg_L + first-a == second
                    assert expr == disk(first, nu, k, (-a, -b))
                    cases[d] += 1
                    found = set()
                    for i in range(first+1):
                        for j in range(nu+1):
                            upper = disk(i, j, k, O)
                            lower = disk(first-i, nu-j, k, (-a, -b))
                            assert multiply(upper, lower) == expr
                            found.add((normal(upper), normal(lower)))
                            pairs[d] += 1
                            mixed[d] += int(i*nu != j*first)
                            expressions.add((d, tuple(sorted(upper.items())),
                                             tuple(sorted(lower.items()))))
                    assert len(found) == (first+1)*(nu+1)
    totals = [(d, cases[d], pairs[d], mixed[d]) for d in cases]
    assert totals == [(1, 50, 1034, 858), (2, 23, 261, 194),
                      (3, 7, 54, 36), (4, 3, 18, 10)]
    assert len(expressions) == sum(pairs.values()) == 1367
    print('Two equations: data, ordered pairs, non-proportional pairs',
          totals,
          'literal expressions with degree fixed:', len(expressions))


def normal3(poly, ordered=False):
    """GL(3,Z) normal form for a positive Laurent sum with spanning support.

    Pick triples greedily by invariant labels, trying every tie. Record all
    coordinates relative to each triple by Cramer's rule. Equal arrays give
    a rational change of basis sending the supports onto each other. As the
    supports generate the lattice, the rational change is integral both ways.
    """
    def cross(v, w):
        a, b, c = v
        x, y, z = w
        return b*z-c*y, c*x-a*z, a*y-b*x

    def dot(v, w):
        return v[0]*w[0] + v[1]*w[1] + v[2]*w[2]

    def det(u, v, w):
        return dot(u, cross(v, w))

    def least(candidates):
        items = list(candidates)
        key = min(labels[w] for w in items)
        return [w for w in items if labels[w] == key]

    assert hermite_normal_form(sp.Matrix(list(poly)).T) == sp.eye(3)
    # Adjugate of sum of weighted outer products gives an invariant norm.
    moment = [[sum(n*u[i]*u[j] for u, n in poly.items())
               for j in range(3)] for i in range(3)]
    adj = [cross(moment[j], moment[k]) for j, k in ((1, 2), (2, 0), (0, 1))]
    labels = {u: (n, dot(u, [dot(r, u) for r in adj])) for u, n in poly.items()}
    best = None
    for a in least(poly):
        for b in least(w for w in poly if any(cross(a, w))):
            for c in least(w for w in poly if det(a, b, w)):
                q = det(a, b, c)
                sign = 1 if q > 0 else -1
                rows = cross(b, c), cross(c, a), cross(a, b)
                key = (abs(q), tuple(sorted(
                    (n, u[2] if ordered else 0, *(sign*dot(r, u) for r in rows))
                    for u, n in poly.items())))
                if best is None or key < best:
                    best = key
    return best


def check_quadrilaterals():
    """Four smooth normal cones, plus all GL(3,Z) changes for the sum."""
    def face(i, j, k, a, b, height):
        return {(p-a, r-b, height): comb(i, p)*comb(j+k*p, r)
                for p in range(i+1) for r in range(j+k*p+1)}

    expected = {1: (24, 180, 324, 528, 267, 267),
                2: (11, 56, 68, 135, 69, 67),
                3: (4, 16, 15, 35, 18, 16),
                4: (2, 7, 6, 12, 7, 7)}
    for d, counts in expected.items():
        shapes = set()
        for a, c, b, e in product(range(1, 12//d), repeat=4):
            m, n = a+c, b+e
            if d*(1+a*c+b*e) != 12 or d*a*b*c*e != m*n:
                continue
            if n % a or n % c or m % b or m % e:
                continue
            if any(gcd(v, w) != 1 for v in (a, c) for w in (b, e)):
                continue
            if b > e:
                continue
            if a <= c and (a, c) <= (b, e):
                shapes.add((a, c, b, e, 0))
            for k in range(1, (n-1)//a+1):
                shapes.add((a, c, b, e, k))

        sums = Counter()
        oriented, unoriented, full = set(), set(), {}
        for a, c, b, e, k in sorted(shapes):
            m, nu = a+c, b+e-k*a
            sums[0] += 1
            sums[1] += m+nu
            sums[2] += m*nu
            for i, j in product(range(m+1), range(nu+1)):
                p = face(i, j, k, 0, 0, 1)
                p.update(face(m-i, nu-j, k, a, b, -1))
                order = normal3(p, True)
                other = normal3({(x, y, -z): t for (x, y, z), t in p.items()}, True)
                oriented.add(order)
                unoriented.add(min(order, other))
                full.setdefault(normal3(p), set()).add(min(order, other))
        result = tuple(sums[t] for t in range(3)) + (
            len(oriented), len(unoriented), len(full))
        assert result == counts, (d, result)
        assert max(map(len, full.values())) == (2 if d in (2, 3) else 1)
        print('Smooth normal fan, d', d, 'raw coefficients and orbit counts:', result)


def interval_models():
    """All unordered pairs of intervals up to simultaneous t reversal."""
    for b, e in ((2, 2), (2, 1), (1, 1)):
        intervals = [(l, u) for l in range(-b, e+1) for u in range(l, e+1)]
        for (l, u), (m, v) in product(intervals, repeat=2):
            if min(l, m) != -b or max(u, v) != e:
                continue
            if (b == 2 and l != m) or (e == 2 and u != v):
                continue
            pair = (l, u), (m, v)
            if pair[0] > pair[1]:
                continue
            if b == e and pair > tuple(sorted(((-u, -l), (-v, -m)))):
                continue
            r, s = u-l, v-m
            d = 12-r-s-2//b-2//e
            yield d, l, r, m, s


def split_winding(l, r, m, s, i, j):
    """W in the basis z, z*x, t. Both positive columns have winding one."""
    poly = {}
    for x, y, offset, power in ((1, 0, 0, i), (-1, 0, l, r-i),
                                 (0, 1, 0, j), (0, -1, m, s-j)):
        for a in range(power+1):
            poly[x, y, offset+a] = comb(power, a)
    # Convert to basis x, t, z for normal3 with winding recorded.
    f = {(y, t, x+y): n for (x, y, t), n in poly.items()}
    rev = {(x, y, -z): n for (x, y, z), n in f.items()}
    return normal3(f), min(normal3(f, True), normal3(rev, True))


def check_sum_ambiguity():
    # d, l, R, m, S, representatives for i,j ; the partner is i,S-j.
    exceptions = [
        (2, -2, 4, -2, 4, [(0, 0), (0, 1), (1, 1)]),
        (3, -2, 3, -2, 3, [(0, 0), (0, 1), (1, 1)]),
        (4, -1, 2, -1, 2, [(0, 0)]),
        (4, -2, 2, -2, 3, [(0, 0), (0, 1)]),
        (5, -1, 1, -1, 2, [(0, 0)]),
        (5, -2, 1, -2, 3, [(0, 0), (0, 1)]),
        (6, -1, 1, 0, 1, [(0, 0)]),
    ]
    groups = {}
    raw = 0
    intervals = list(interval_models())
    for d, l, r, m, s in intervals:
        for i, j in product(range(r+1), range(s+1)):
            raw += 1
            full, marked = split_winding(l, r, m, s, i, j)
            groups.setdefault((d, full), set()).add(marked)
    assert len(intervals) == 12 and raw == 93
    assert len(groups) == 28 and sum(map(len, groups.values())) == 41
    collisions = {k: v for k, v in groups.items() if len(v) > 1}
    assert len(collisions) == 13 and all(len(v) == 2 for v in collisions.values())
    for d, l, r, m, s, entries in exceptions:
        for i, j in entries:
            u, a = split_winding(l, r, m, s, i, j)
            v, b = split_winding(l, r, m, s, i, s-j)
            assert u == v and a != b and collisions.pop((d, u)) == {a, b}
    assert not collisions
    # For the flag row also identify the second pair in the gap-two coordinates.
    assert split_winding(-1, 1, 0, 1, 0, 1) == split_winding(-1, 0, -1, 2, 0, 1)
    print('Width two: 12 interval pairs, 93 choices, 41 unordered pairs, '
          '28 sums, 13 two-element fibres.')


def check_weighted_returns():
    """Triangle symmetries and the three evaluations on the central P^1."""
    # A linear map preserving the kernels at 0, 1, infinity is scalar.
    a, b, c, d = sp.symbols('a b c d')
    mat = sp.Matrix([[a, b], [c, d]])
    tests = [sp.Matrix([1, 0]), sp.Matrix([0, 1]), sp.Matrix([1, 1])]
    conditions = [sp.Matrix.hstack(u, mat*u).det() for u in tests]
    assert sp.linsolve(conditions, (a, b, c, d)) == {(d, 0, 0, d)}
    s = sp.symbols('s')
    for degree, weights, ct in [(1, (1, 2, 3), 60), (2, (1, 1, 2), 12)]:
        m = sum(weights)
        ref = torus(degree, 1)
        assert ref[O] == ct == factorial(m)//prod(factorial(w) for w in weights)
        vertices = [sp.Matrix([m*x-weights[0], m*y-weights[1]]) for x, y in triangle]
        base = sp.Matrix.hstack(*vertices[:2])
        sym = []
        for v, w, u in permutations(vertices):
            change = sp.Matrix.hstack(v, w)*base.inv()
            if change*vertices[-1] != u or abs(change.det()) != 1:
                continue
            assert all(x.is_Integer for x in change)
            assert {tuple(change*sp.Matrix(k)): n for k, n in ref.items()} == ref
            # Even on allowing arbitrary translations, the only map fixing
            # the zero divisor pointwise is the identity.
            factors = [sp.cancel(s**(x-i)*(-1-s)**(y-j))
                       for (x, y), (i, j) in zip(change.T.tolist(), (S, T))]
            assert all(z.is_number for z in factors) == (change == sp.eye(2))
            sym.append(change)
        assert len(sym) == degree
        assert 2*degree//len(sym) == 2
        print('Degree', degree, 'central triangle, constant term', ct, 'symmetries', len(sym))


def check_lifted_mutations():
    """Check the two lattices, both factors and the pulled-back valuations."""
    for m, v, w, vertices, alpha, basis in [
        (3, (-1, -1), (2, -1), [S, T, (-1, -1)], (-1, -1), [(2, 1), (1, 2)]),
        (2, (1, -1), (1, 1), [S, T, (-1, 0), (0, -1)], (-1, 0), [(1, 1), (1, -1)]),
    ]:
        def det(p, r):
            return p[0]*r[1]-p[1]*r[0]

        def project(p):
            a, b = basis
            den = det(a, b)
            assert abs(den) == m and sum(p) % m == 0
            x, y = det(p, b)//den, det(a, p)//den
            assert (x*a[0]+y*b[0], x*a[1]+y*b[1]) == p
            return x, y

        def power(f, n):
            q = {O: 1}
            for _ in range(n):
                q = multiply(q, f)
            return q

        dirs = [v, w, tuple(-x for x in v), tuple(-x for x in w)] * 32
        a = [0, 1]
        q = dict.fromkeys(vertices, 1)
        heights = []
        for k, direction in enumerate(dirs):
            a.append(m*a[-1]-a[-2])
            u = direction
            for r in reversed(dirs[:k]):
                coef = min(0, det(r, u))
                u = tuple(x+coef*y for x, y in zip(u, r))
            if k >= 2:
                assert u == tuple(-a[k-1]*x-a[k-2]*y for x, y in zip(v, w))
            h = -min(u[0]*x+u[1]*y for x, y in vertices)
            heights.append(h)
            # Literal polynomial checks before the support becomes large.
            if k >= (6 if m == 3 else 13):
                continue
            lengths = Counter()
            for p in q:
                lengths[direction[0]*p[0]+direction[1]*p[1]] += 1
            assert -min(lengths) == h and lengths[-h] >= h+1
            assert all((x+y) % m == 1 for x, y in q)
            g = {project((x-alpha[0], y-alpha[1])): c for (x, y), c in q.items()}
            assert len(g) == len(q) and len(g) > 2
            ga, gb = list(g)[:2]
            assert any(det((x-ga[0], y-ga[1]), (gb[0]-ga[0], gb[1]-ga[1]))
                       for x, y in g)
            if k < 4:
                unit = {project((m*alpha[0], m*alpha[1])): 1}
                phi = {project(p): c for p, c in power(q, m).items()}
                for ell in range(1, m):
                    lower = multiply(unit, power(g, m-ell))
                    assert multiply(power(g, ell), lower) == phi
                if k == 0:
                    assert phi == torus(6-m, 1)
            q = mutation(q, direction)
        assert all(h > prev for h, prev in zip(heights[3:], heights[2:]))
        print('Lattice index', m, 'first pole orders', heights[:8],
              'checked 128 tropical directions.')


if __name__ == "__main__":
    counts = [check(*row) for row in data]
    assert sum(counts[:9]) == 53 and sum(counts[9:]) == 6
    check_cones()
    check_twists()
    check_weighted_returns()
    check_two_equations()
    check_quadrilaterals()
    check_sum_ambiguity()
    check_lifted_mutations()
