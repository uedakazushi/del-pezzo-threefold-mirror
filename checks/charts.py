"""Checks for the torus charts, using exact integer and rational arithmetic.

For each row, consider all factorizations in the chosen two-variable
chart, modulo units, with the two factors ordered.  These are candidates
for disk potentials. Their Lagrangian realizability is not assumed.
"""
from collections import defaultdict
from itertools import combinations, permutations, product
from math import comb, gcd, isqrt, prod

import sympy as sp
from sympy.matrices.normalforms import hermite_normal_form

from fibres import OTHERS, intersections
from ktheory import boundary, smith
from lattices import roots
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


def check_page(d, p):
    """Test the substitutions at all horizontal boundary curves on the page."""
    rays = boundary(p)
    assert sum(q for q, m in rays.values()) == 12-d
    u = sp.Symbol('u')

    def laurent(f):
        num, den = sp.fraction(sp.cancel(f))
        assert len(sp.Poly(den, x, y).terms()) == 1
        return sp.Poly(num, x, y).as_expr()/den

    count = 0
    for (a, b), (q, m) in sorted(rays.items()):
        # v=(a,b) is the valuation of the boundary divisor to be blown up.
        # Complete it to a basis (v,w), with w another active ray if needed.
        choices = [(c, e) for c, e in sorted(rays) if abs(a*e-b*c) == 1]
        if not choices:
            assert d == 8
            choices = [(1, 0)]
        c, e = choices[0]
        g = sum(t*x**(i*a+j*b)*y**(i*c+j*e) for (i, j), t in p.items())
        # On each exceptional component x/(1+y)^r is a coordinate.
        h = g
        for r in range(1, q+1):
            previous = h
            h = laurent(previous.subs(x, x*(1+y)))
            value = sp.cancel(h.subs(y, -1))
            if r < q:
                assert value == 0
            else:
                assert sp.diff(value, x) != 0
            count += 1
            if d == 8:
                assert q == 1 and (a+b) % 2 == 0 and (c+e) % 2
                assert sp.cancel(g.subs(y, -1)) == 0
                assert sp.cancel(g.subs(x, -x) + g) == 0
                continue
            # Change w before the r-th step. The rays (1,0),(0,1)
            # still form a basis, with the latter still active.
            first = laurent(previous.subs(y, y*(1+x)))
            second = laurent(first.subs(x, x*(1+y)))
            # Verify the exceptional chart formula by testing both
            # coordinates of the inverse, then its value at the endpoint.
            xx = (1+x)/(1+u)
            yy = (u*x-1)/(1+x)
            assert sp.cancel(xx*(1+yy)-x) == 0
            assert sp.cancel(yy*(1+xx*(1+yy))-(u*x-1)) == 0
            assert (xx.subs({x: 0, u: 0}), yy.subs({x: 0, u: 0})) == (1, -1)
            assert sp.cancel(second.subs({x: 1, y: -1})
                             - laurent(previous.subs(y, u*x-1).subs(u, 0)).subs(x, 0)) == 0
            count += 1
    return 1+count


def det(v, w):
    return v[0]*w[1] - v[1]*w[0]


def dot(p, v):
    return p[0]*v[0] + p[1]*v[1]


def change_chart(poly, v, q):
    """Substitute x=x'(1+y)^q, leaving the basis of exponents fixed."""
    a, b = v
    result = defaultdict(int)
    slices = defaultdict(dict)
    for p, c in poly.items():
        slices[dot(p, v)][p] = c
    for level, row in slices.items():
        power = q*level
        if power < 0:
            # Exact division by 1+X^(-b,a), ordered from the lowest term.
            for _ in range(-power):
                quotient = {}
                lo = min(row, key=lambda p: det(v, p))
                hi = max(row, key=lambda p: det(v, p))
                i, j = lo
                last = 0
                while (i, j) != hi:
                    assert det(v, (i, j)) < det(v, hi)
                    last = row.get((i, j), 0)-last
                    if last:
                        quotient[i, j] = last
                    i, j = i-b, j+a
                assert last == row[hi]
                row = quotient
            result.update(row)
        else:
            for (i, j), c in row.items():
                for r in range(power+1):
                    result[i-r*b, j+r*a] += c*comb(power, r)
    return {p: c for p, c in result.items() if c}


def polygon_data(poly):
    """Recover the T-cone multiplicities, and test edge coefficients."""
    def half(points):
        result = []
        for a, b in points:
            while len(result) >= 2:
                i, j = result[-2]
                r, s = result[-1]
                if det((r-i, s-j), (a-i, b-j)) > 0:
                    break
                result.pop()
            result.append((a, b))
        return result[:-1]

    vertices = half(sorted(poly)) + half(sorted(poly, reverse=True))
    data = {}
    for (a, b), (c, e) in zip(vertices, vertices[1:]+vertices[:1]):
        assert gcd(a, b) == poly[a, b] == 1
        length = gcd(c-a, e-b)
        i, j = (c-a)//length, (e-b)//length
        u = -j, i
        height = -dot(u, (a, b))
        assert height > 0 and length % height == 0
        data[u] = length//height
        for r in range(length+1):
            assert poly[a+i*r, b+j*r] == comb(length, r)
    return vertices, data


def symmetry_count(poly):
    """Check all cyclic and anticyclic permutations of the vertices."""
    vertices, _ = polygon_data(poly)
    basis = sp.Matrix(vertices[:2]).T
    count = 0
    for row in (vertices, vertices[::-1]):
        for shift in range(len(vertices)):
            image = row[shift:]+row[:shift]
            matrix = sp.Matrix(image[:2]).T*basis.inv()
            if abs(matrix.det()) != 1 or not all(x.is_Integer for x in matrix):
                continue
            a, b, c, e = map(int, matrix)
            def transform(p):
                i, j = p
                return a*i+b*j, c*i+e*j
            if list(map(transform, vertices)) != image:
                continue
            assert {transform(p): f for p, f in poly.items()} == poly
            count += 1
    return count


def check_orbits(d, rho, poly):
    symmetry = symmetry_count(poly)
    root = roots(d, rho)
    others = OTHERS[d, rho]
    rank = 9-d-root.rows-sum(m-1 for m in others)
    assert rank == int(d == 7)
    if rank:
        return symmetry, 'infinite'
    disc = d*abs(int(root.det()))*prod(others)
    assert isqrt(disc)**2 == disc
    size = 2*isqrt(disc)
    assert size % symmetry == 0
    return symmetry, size//symmetry


def check_arm_triangles(limit=512):
    """Check §19 of thimbles.tex from the lattice vertices, then enumerate roots."""
    for degree, m, weights in ((1, 6, (1, 2, 3)),
                               (2, 4, (1, 1, 2)),
                               (3, 3, (1, 1, 1))):
        p = tuple(m//b for b in weights)
        a, b, c = weights
        # Opposite vertex i is labelled by edge i, even when orientation reverses.
        start = ((m-a, -b), (-a, m-b), (-a, -b))

        def inspect(vertices):
            n, adjacent, normals = [], [], []
            for i, point in enumerate(vertices):
                j, k = (i+1) % 3, (i+2) % 3
                high, low = vertices[j], vertices[k]
                dx, dy = high[0]-low[0], high[1]-low[1]
                length = gcd(dx, dy)
                area = abs(det(high, low))
                assert gcd(*point) == 1 and length % m == area % length == 0
                height = area//length
                assert length == p[i]*height
                n.append(length//m)
                tangent = dx//length, dy//length
                normals.append((-tangent[1], tangent[0]))
                # Full mutation replaces one whole edge by a point. The
                # opposite vertex stretches by q times its positive level.
                new_length = p[i]*abs(det(tangent, point))
                row = [None]*3
                row[i], row[k] = low, point
                row[j] = tuple(u+new_length*v for u, v in zip(point, tangent))
                adjacent.append(tuple(row))
            for i in range(3):
                assert abs(det(normals[i-2], normals[i-1])) == n[i]
                assert all((x-y) % m == 0 for x, y in zip(vertices[i], vertices[0]))
            assert gcd(*n) == 1
            assert sum(w*x*x for w, x in zip(weights, n)) == m*prod(n)
            return tuple(n), adjacent

        todo, marked, types = [start], set(), {}
        while todo:
            v = todo.pop()
            n, children = inspect(v)
            if n in marked:
                continue
            marked.add(n)
            key = tuple(sorted(zip(weights, n)))
            sym = 0
            for perm in permutations(range(3)):
                v0, v1, v2 = [v[t] for t in perm]
                # Cramer's rule for the linear map sending the first two rays.
                den = det(v[0], v[1])
                rows = [(v0[j]*v[1][1]-v1[j]*v[0][1],
                         v1[j]*v[0][0]-v0[j]*v[1][0]) for j in range(2)]
                is_sym = (abs(det(v0, v1)) == abs(den)
                          and all(x % den == 0 for row in rows for x in row)
                          and all(dot(row, v[2]) == y*den for row, y in zip(rows, v2)))
                assert is_sym == all((weights[t], n[t]) == (weights[i], n[i])
                                     for i, t in enumerate(perm))
                sym += is_sym
            assert (2*degree) % sym == 0
            types[key] = 2*degree//sym
            smaller = 0
            for i, child in enumerate(children):
                other, neighbours = inspect(child)
                assert neighbours[i] == v
                expected = list(n)
                expected[i] = p[i]*n[i-1]*n[i-2]-n[i]
                assert tuple(expected) == other
                smaller += sum(other) < sum(n)
                if sum(other) <= limit:
                    todo.append(child)
            assert smaller == int(n != (1, 1, 1))

        # Independent finite search, without using mutation or descent.
        solutions = set()
        for x in range(1, limit-1):
            for y in range(1, limit-x):
                u = m*x*y
                discriminant = u*u-4*c*(a*x*x+b*y*y)
                if discriminant < 0:
                    continue
                root = isqrt(discriminant)
                if root*root == discriminant:
                    for num in {u-root, u+root}:
                        z, rem = divmod(num, 2*c)
                        if rem == 0 and z > 0 and x+y+z <= limit:
                            solutions.add((x, y, z))
        assert marked == solutions
        print('Arm triangles, degree', degree, 'sum <=', limit, 'ordered, shapes, charts:',
              len(marked), len(types), sum(types.values()))


def check_proportional():
    """Compare edge lengths with multiplicities computed in QQ[x,y]."""
    from periods import WEIGHTS

    triples = {
        1: {(6, 3, 2): 6, (5, 5, 1): 5, (8, 2, 1): 4, (9, 1, 1): 3},
        2: {(4, 4, 2): 4, (6, 3, 1): 3, (8, 1, 1): 2},
        3: {(3, 3, 3): 3, (6, 2, 1): 2},
        4: {(4, 2, 2): 2},
    }
    totals = defaultdict(int)
    triangle_cases = set()
    for d, rho, _, _, _, ncrit in table():
        if d in WEIGHTS:
            weights = WEIGHTS[d]
            m = sum(weights)
            powers = [m//b for b in weights]
            assert m*prod(p-1 for p in powers) == ncrit
            for i, b in enumerate(weights):
                n = m-b
                per_group = powers[i]*prod(p-1 for j, p in enumerate(powers) if j != i)
                assert n*per_group == ncrit
                assert n in triples[d].values()
        # Include every path of up to two edge choices, moving any
        # positive number of available cuts at once. Compare Laurent
        # expressions, without quotienting by changes of basis.
        seen = set()
        layer = [torus(d, rho)]
        for depth in range(3):
            next_layer = []
            for f in layer:
                key = frozenset(f.items())
                if key in seen:
                    continue
                seen.add(key)
                vertices, data = polygon_data(f)
                assert sum(data.values()) == 12-d
                if depth < 2:
                    next_layer.extend(change_chart(f, ray, t)
                                      for ray, q in data.items()
                                      for t in range(1, q+1))
                if len(f) > 144:
                    continue
                e = gcd(*(gcd(i-s, j-t) for (i, j), (s, t)
                          in zip(vertices, vertices[1:]+vertices[:1])))
                a, b = min(i for i, j in f), min(j for i, j in f)
                poly = sp.Poly.from_dict({(i-a, j-b): u for (i, j), u in f.items()},
                                         gens=(x, y), domain=sp.ZZ)
                unit, parts = poly.sqf_list()
                assert abs(unit) == 1 and gcd(*(k for _, k in parts)) == e
                assert d*e <= 9
                root = prod(g**(k//e) for g, k in parts)
                assert root**e*unit == poly
                for t in range(1, e):
                    assert root**t * (unit * root**(e-t)) == poly
                if d <= 4 and len(data) == 3:
                    q = tuple(sorted(data.values(), reverse=True))
                    assert e == triples[d][q] and len(parts) == 1
                    assert root.is_irreducible
                    triangle_cases.add((d, q))
                totals[e] += 1
            layer = next_layer
    assert triangle_cases == {(d, q) for d in triples for q in triples[d]}
    print('Proportional factorizations by edge gcd:', sorted(totals.items()),
          'total:', sum(totals.values()), 'triangle rows:', len(triangle_cases))


def check_long_edges(d, poly, steps=12):
    """Compute the Laurent transforms, independently of the ray recurrence."""
    start = poly
    if d <= 5:
        v, w, q = (1, 0), (0, 1), 2
    elif d <= 7:
        start = change_chart(start, (1, 0), 1)
        v, w, q = (2, -1), (0, 1), 1
    else:
        v, w, q = (1, -1), (1, 1), 1
    assert q*det(v, w) == 2
    moments = (poly.get((0, 0), 0),
               sum(c*poly.get((-i, -j), 0) for (i, j), c in poly.items()))
    current = start
    _, data = polygon_data(start)
    rays = (v, w, tuple(-t for t in v), tuple(-t for t in w))
    for l in range(steps):
        direction = rays[l % 4]
        u = v if l == 0 else tuple((1-l)*a + (2-l)*b for a, b in zip(v, w))
        height = -min(dot(p, u) for p in start)
        assert height == -min(dot(p, direction) for p in current)
        edge = sorted(p for p in current if dot(p, direction) == -height)
        length = gcd(*(a-b for a, b in zip(edge[-1], edge[0])))
        assert length >= q*height and length % height == 0
        assert [current[p] for p in edge] == [comb(length, r) for r in range(length+1)]
        next_data = defaultdict(int)
        for (a, b), multiplicity in data.items():
            k = q*min(0, det(direction, (a, b)))
            if (a, b) == direction:
                assert multiplicity >= q
                multiplicity -= q
                next_data[-a, -b] += q
            if multiplicity:
                next_data[a-k*direction[0], b-k*direction[1]] += multiplicity
        current = change_chart(current, direction, q)
        _, data = polygon_data(current)
        assert data == next_data
        assert sum(data.values()) == 12-d
        assert gcd(*(det(a, b) for a, b in combinations(data, 2))) == 1+(d == 8)
        assert moments == (current.get((0, 0), 0),
                           sum(c*current.get((-i, -j), 0)
                               for (i, j), c in current.items()))
    return height, length


def check_page_cover():
    """The conormals, quotient torus and A1 chart in Lemma 37.13."""
    eight = boundary(torus(8, 1))
    four = boundary(torus(4, 1))
    # Lift the four attaching circles and restrict their covectors.
    lattice = sp.Matrix([[1, 1], [1, -1]])
    circles = sp.Matrix([(-b, a) for a, b in eight]).T
    assert abs(lattice.det()) == 2
    assert hermite_normal_form(circles) == hermite_normal_form(lattice)
    lifted = {}
    for v in eight:
        a, b = lattice.T*sp.Matrix(v)
        degree = gcd(a, b)
        assert degree == 2
        lifted[a//degree, b//degree] = degree
    assert lifted == {v: q for v, (q, _) in four.items()}

    def phi(d, s, t):
        return sum(c*s**i*t**j for (i, j), c in torus(d, 1).items())
    assert sp.cancel(phi(4, x/y, x*y)-phi(8, x, y)**2) == 0

    # The two affine charts at E are (x,u) and (W=x*u^2,V=1/u).
    u, W, V = sp.symbols('u W V')
    left = sp.cancel(phi(4, x, x*u-1))
    right = sp.cancel(phi(4, W*V**2, W*V-1))
    assert sp.cancel(right.subs({W: x*u**2, V: 1/u})-left) == 0
    assert left.subs(x, 0) == right.subs(W, 0) == 0
    assert right.subs(V, 0) == -W
    assert sp.cancel(left/x).subs(x, 0) == -u**2


def check_thimble_tests(d, p):
    """The marking of the page by line bundles, from the Newton polygon."""
    rays = boundary(p)
    positions = [(v, j) for v, (q, _) in rays.items() for j in range(1, q+1)]
    n = len(positions)
    assert n+2 == 14-d
    relations = sp.Matrix([v for v, j in positions])
    assert smith(relations) == [1, 1+(d == 8)]
    assert n-relations.rank() == 10-d
    final_sections = sum(m == 1 for q, m in rays.values())
    assert final_sections == (1, 2, 3, 4, 5, 6, 5, 4)[d-1]

    # Gamma_r is the total transform, so E_j = Gamma_j - Gamma_{j+1}.
    basis = dict(zip(positions, sp.eye(n).columnspace()))
    # P_j = pullback of -K after the first j blowups, in the
    # formal basis P_0, Gamma_1, ..., Gamma_n.  The difference
    # coefficient recipe must work before passing to the quotient.
    anticanonical = sp.Matrix(n+1, n+1, lambda i, j:
                             1 if i == 0 else (-1 if i <= j else 0))
    turns = sp.Matrix(n+1, n, lambda j, r: int(r == j) - int(r+1 == j))
    assert anticanonical*turns == sp.eye(n+1)[:, 1:]
    curves = [u-basis[v, j+1] for (v, j), u in basis.items() if j < rays[v][0]]
    incidence = -sp.Matrix.hstack(*curves) if curves else sp.zeros(n, 0)
    assert incidence.rank() == n-len(rays)
    assert sp.ones(1, n)*incidence == sp.zeros(1, len(curves))
    assert relations.T*incidence == sp.zeros(2, len(curves))
    if d <= 2:
        hyperplane = sum((u for (v, j), u in basis.items() if v == (1, 0)),
                         sp.zeros(n, 1))
        central = hyperplane - sum((u for (v, j), u in basis.items() if j == 1), sp.zeros(n, 1))
        origin = basis[(1, 0), rays[1, 0][0]]
        # The section and fibre components span only over Q in degree two.
        factors = smith(sp.Matrix.hstack(relations, *curves, central, origin))
        assert factors == [1]*(n-1) + [d]

    # Use the same smooth fan as for the thimbles. The three sections
    # 1, s, t of twice the toric boundary distinguish the dense torus.
    compass = [(1, 0), (1, 1), (0, 1), (-1, 1),
               (-1, 0), (-1, -1), (0, -1), (1, -1)]
    fan = [v for v in compass if v in rays or d >= 7 and 0 in v]
    assert set(rays) <= set(fan)
    assert all(det(v, w) == 1 for v, w in zip(fan, fan[1:]+fan[:1]))
    assert all(dot(u, v) >= -2 for v in fan for u in [(0, 0), (1, 0), (0, 1)])
    return n+2


def check_missing_nodes():
    """Section 25 of thimbles. Check the chart and boundary identities."""
    t = sp.symbols('t')

    def laurent(f, u, v):
        g = sp.cancel(f.subs({x: u, y: v}, simultaneous=True))
        assert len(sp.Poly(sp.denom(g), x, y).terms()) == 1
        return g

    five = (1+x)*(1+y)*(1+x+y)/(x*y)
    a, b = x, y
    for i in range(5):
        a, b = b, sp.cancel((1+b)/a)
        assert sp.cancel(laurent(five, a, b)-five) == 0
        assert (a == x and b == y) == (i == 4)
    laurent(five, y/(x*(1+y)), 1/(x*(1+y)))
    assert sp.cancel(1/t/(1+(-1-t)/t)) == -1

    a, b = x*(1+x*y), y/(1+x*y)
    sixf = (1+x)*(1+y)*(1+1/(x*y))
    seven = (1+x+y)*(1+1/(x*y))
    eight = x+y+1/x+1/y
    for f in (sixf, seven, eight):
        laurent(f, a, b)
    laurent(eight, x*(1+x/y), y*(1+x/y))
    laurent(laurent(sixf, x*(1+y), y), x, y*(1+x))
    assert sp.cancel(t/(1-1/(1+t))).subs(t, 0) == 1
    for f, polynomial in [(seven, x**2+x-1), ((1+x+y)*(1+1/x+1/y), x**2+x+1)]:
        assert sp.cancel(f.subs(y, -1-x)) == 0
        factor = sp.cancel((f/(1+x+y))).subs(y, -1-x)
        assert sp.Poly(sp.numer(sp.cancel(factor)), x).monic().as_expr() == polynomial
        assert sp.Poly(polynomial, x).is_irreducible
    roots = sp.solve(x**2+x-1, x)
    assert sp.simplify((roots[0]/roots[1])**2 - 1) != 0

    sixp = (1+x+y)*(1+1/x+1/y)
    g = laurent(laurent(sixp, x*(1+y), y), x, y*(1+x))
    u = x*y
    assert sp.cancel(g-x*(1+u)**2/u-(1+u)/x-3-2*u) == 0
    for a, b in [(x*(1+y/x), y*(1+y/x)), (x*(1+u), y/(1+u)),
                 (x/(1+u)**2, y*(1+u)**2)]:
        laurent(g, a, b)
    a, b = -t/(1+t)**2, t*(1+t)**2/(t**2+t+1)
    assert sp.cancel(g.subs({x: a, y: b})) == 0
    assert sp.cancel(b*(1+a)-t) == 0 and sp.cancel(a*(1+t)+t/(1+t)) == 0
    for r, c, d, i, j in [(0, a/(1+b/a), b/(1+b/a), sp.Rational(1, 3), -sp.Rational(1, 3)),
                          (sp.oo, a/(1+a*b), b*(1+a*b), -1, 1),
                          (-1, a*(1+a*b)**2, b/(1+a*b)**2, 1, -1)]:
        assert (sp.limit(c, t, r), sp.limit(d, t, r)) == (i, j)
    print('Curves in I_2, I_3 and I_5: Laurent and boundary identities verified.')


def check(d, rho):
    p = torus(d, rho)
    probes = check_thimble_tests(d, p)
    atlas = check_page(d, p)
    height, length = check_long_edges(d, p)
    sym, number = check_orbits(d, rho, p)
    assert (sym, number) == [(1, 2), (2, 2), (6, 1), (8, 1), (2, 5),
                              (12, 1), (2, 'infinite'), (8, 1)][d-1]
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
          'ordered splittings =', splits, 'period =', period, 'page charts =', atlas,
          'last pole and edge =', (height, length), 'orbit =', number,
          'thimble tests =', probes)
    return bound, splits


if __name__ == "__main__":
    check_page_cover()
    check_arm_triangles()
    check_proportional()
    check_missing_nodes()
    cases = [check(d, rho) for d, rho, *_ in table()]
    assert [a for a, _ in cases] == [sp.Rational(i, j) for i, j in [
        (0, 1), (3, 2), (4, 3), (5, 4), (6, 5),
        (7, 6), (7, 6), (1, 2), (1, 2)]]
    assert [b for _, b in cases] == [7, 5, 4, 9, 8, 8, 4, 4, 4]
