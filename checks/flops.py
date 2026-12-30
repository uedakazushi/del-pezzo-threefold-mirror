"""Counts and local chart tests for xy=f_d^h.  Run with python3 checks/flops.py."""
from collections import Counter
from functools import lru_cache
from itertools import combinations, product
from math import comb, factorial, prod

from sympy import Matrix, Poly, Symbol, factor_list, groebner

from fibres import intersections
from numerics import table
from pencils import x, y
from periods import torus


def data(d, rho):
    Q, _ = intersections(d, rho)
    v, = Q.nullspace()
    m = tuple(int(x / min(v)) for x in v)
    pairs = [(i, j) for i, j in combinations(range(len(m)), 2)
             for _ in range(int(Q[i, j]))]
    return m, pairs


def traces(m, pairs):
    """Cartier-Foata inclusion-exclusion; parallel edges commute in neither case."""
    n = len(m)
    independent = [s for r in range(1, n+1) for s in combinations(range(n), r)
                   if not any(i in s and j in s for i, j in pairs)]

    # Mixed radices encode each coefficient by a single index.
    strides = [prod(u+1 for u in m[i+1:]) for i in range(n)]
    offsets = [([], []) for _ in range(1 << n)]
    for mask, changes in enumerate(offsets):
        for s in independent:
            if all(mask & (1 << i) for i in s):
                changes[len(s) % 2].append(sum(strides[i] for i in s))
    dp = [1]
    for u in product(*(range(v+1) for v in m)):
        mask = sum(1 << i for i, x in enumerate(u) if x)
        if mask:
            k = len(dp)
            sub, add = offsets[mask]
            dp.append(sum(dp[k-t] for t in add)-sum(dp[k-t] for t in sub))
    return dp[-1]


def paths(a, b):
    for h in combinations(range(a+b), a):
        s = [(0, 0)]
        for i in range(a+b):
            x0, y0 = s[-1]
            s.append((x0+int(i in h), y0+int(i not in h)))
        yield s


def separated_opens(m, n):
    """Thimbles 28.5. Recover maximal sets directly from positive arc orders."""
    points = set(product(range(m+1), range(n+1)))
    graph = {p: set() for p in points}
    orders = list(product(range(1, n+1), range(1, m+1)))
    for p, q in combinations(points, 2):
        r, s = p[0]-q[0], p[1]-q[1]
        witness = any(r*u+s*v == 0 for u, v in orders)
        assert witness == (r*s < 0)
        if witness:
            assert r*abs(s)+s*abs(r) == 0
        else:
            graph[p].add(q)
            graph[q].add(p)

    def maximal(chosen, allowed, excluded):
        if not allowed and not excluded:
            yield frozenset(chosen)
            return
        pivot = max(allowed | excluded, key=lambda x: len(allowed & graph[x]))
        for v in allowed - graph[pivot]:
            yield from maximal(chosen | {v}, allowed & graph[v], excluded & graph[v])
            allowed.remove(v)
            excluded.add(v)

    opens = list(maximal(set(), points.copy(), set()))
    assert len(opens) == comb(m+n, m)
    assert set(opens) == set(map(frozenset, paths(m, n)))
    return len(opens)


def check_local(m, n):
    """Unimodularity, coordinate ratios, local flop and chart criterion."""
    A = [(1, 0, v) for v in range(m+1)]
    B = [(0, 1, v) for v in range(n+1)]
    for path in paths(m, n):
        for (k, a), (k1, a1) in zip(path, path[1:]):
            if k != k1:
                triangle = Matrix([A[k], A[k1], B[a]])
            else:
                triangle = Matrix([B[a], B[a1], A[k]])
            assert abs(triangle.det()) == 1
            u = Matrix([-k, -a, 1])
            v = Matrix([k1, a1, -1])
            assert list(triangle*u) == [0, 1, 0]
            assert list(triangle*v) == [1, 0, 0]
        for s, t in product(range(m+1), range(n+1)):
            regular = all((s-k)*(t-a) >= 0 for k, a in path)
            assert regular == ((s, t) in path)
        for i in range(1, m+n):
            (a, b), (k, l), (s, t) = path[i-1:i+2]
            # The wall relation gives the degree against a test divisor.
            prev = A[a] if k > a else B[b]
            post = A[s] if s > k else B[t]
            if a != k and t != l or b != l and s != k:
                assert Matrix(prev)+Matrix(post) == Matrix(A[k])+Matrix(B[l])
            else:
                assert Matrix(prev)+Matrix(post) == 2*Matrix(A[k] if a != k else B[l])


@lru_cache(maxsize=None)
def primitive_orbit(s, t):
    """The two rays span a saturated plane with primitive normal u."""
    basis = Matrix([(1, 0, s), (0, 1, t), (0, 0, 1)])
    assert basis.det() == 1
    return tuple(basis.inv()[:, 2])


def check_levels(m, n):
    """Open sets of Thimbles, Theorem 1.8, at smooth points and crossings."""
    count = 0
    for path in paths(m, n):
        for h in range(1, 17):
            walk = [(a*m+k, a*n+l) for a in range(h) for k, l in path[:-1]]
            walk.append((h*m, h*n))
            # Order along a ray on the two sides of the local polygon.
            def orders(v, k, l):
                return v[0]+v[2]*k, v[1]+v[2]*l

            assert len(walk) == h*(m+n)+1 and len(set(walk)) == len(walk)
            for a in range(h):
                xi = -a*m, -a*n, 1
                eta = (a+1)*m, (a+1)*n, -1
                assert tuple(x+y for x, y in zip(xi, eta)) == (m, n, 0)
                valid = [i for i, (k, l) in enumerate(walk)
                         if min(*orders(xi, k, l), *orders(eta, k, l)) >= 0]
                assert valid == list(range(a*(m+n), (a+1)*(m+n)+1))
            # At multiples of the full block, x/f^a restricts to a
            # generator of the orbit lattice. For a smooth component,
            # discard the second (dummy) valuation.
            levels = [1]
            if (m, n) == (3, 0):
                levels.append(3)
            if (m, n) == (2, 0) or ((m, n) == (2, 2) and path[2] == (1, 1)):
                levels.append(2)
            for e in levels:
                for a in range(e*h+1):
                    s, t = a*m//e, a*n//e
                    u = -s, -t, 1
                    units = [i for i, (k, l) in enumerate(walk)
                             if orders(u, k, l) == (0, 0)]
                    assert units == [a*(m+n)//e]
                    assert primitive_orbit(s, t) == u
                    count += 1
    return count


def flop_defects(h):
    """Eq. (14.4) of thimbles: transport cycles along every reduced edge.
    Symbols 0,...,h-1 and h,...,2*h-1 are the two chains.
    """
    words = []
    for path in paths(h, h):
        words.append(tuple(i if i < a else h+j
                           for (i, j), (a, b) in zip(path, path[1:])))
    size = 2*h
    assert len(set(words)) == comb(size, h)
    # Reconstruct the order from the degree vectors on individual curves.
    assert len({frozenset(zip(w, w[1:])) for w in words}) == len(words)
    edges = 0
    for start in words:
        pos = {b: i for i, b in enumerate(start)}
        inversions = {w: [(b, c) for c, b in combinations(w, 2)
                          if pos[b] < pos[c]] for w in words}
        order = sorted(words, key=lambda w: len(inversions[w]))
        for slopes in (tuple(range(size)), tuple(-x for x in range(size)),
                       tuple(pos[x] % 3 for x in range(size))):
            cycles = {start: [0]*(size-1)}
            for w in order:
                # Direct expansion of the inversion roots in the final basis.
                want = [0]*(size-1)
                permitted = True
                for b, c in inversions[w]:
                    d = slopes[c]-slopes[b]
                    permitted &= d in (-1, 0)
                    for j in range(w.index(c), w.index(b)):
                        want[j] -= d*(d+1)//2
                assert cycles[w] == want and (not any(want)) == permitted
                for j, (b, c) in enumerate(zip(w, w[1:])):
                    if b//h == c//h or pos[b] > pos[c]:
                        continue
                    u = w[:j]+(c, b)+w[j+2:]
                    y = cycles[w].copy()
                    d = slopes[c]-slopes[b]
                    # Filter O_D(j,j) and use the Euler characteristic on P^1.
                    loss = sum(range(1, d+1)) if d >= 0 else sum(range(-d))
                    y[j] = ((y[j-1] if j else 0) - y[j] - loss
                            + (y[j+1] if j+1 < size-1 else 0))
                    assert cycles.setdefault(u, y) == y
                    edges += 1
    return len(words)**2, edges


def visible(d, rho):
    p = torus(d, rho)
    ax, ay = (min(v[i] for v in p) for i in range(2))
    polynomial = Poly(sum(c*x**(a-ax)*y**(b-ay) for (a, b), c in p.items()), x, y)
    _, fac = factor_list(polynomial)
    orders = [m for _, m in fac]
    edges = []
    for i, j in combinations(range(len(fac)), 2):
        # Invert the two coordinates before eliminating the second variable.
        w = Symbol("w")
        g = groebner([w*x*y-1, fac[i][0].as_expr(), fac[j][0].as_expr()],
                     w, y, x, order="lex")
        if 1 in g:
            continue
        px = Poly(g.polys[-1].as_expr(), x)
        assert px.degree() in [1, 2] and px.is_sqf and px.eval(0) != 0
        assert any(f.LM().exponents == (0, 1, 0) for f in g.polys)
        edges.append((i, j, px.degree()))
    return orders, edges


def symmetric_box(lengths):
    """Partition a product of chains, then extend all chains to maximal paths."""
    chains = [[()]]
    for n in lengths:
        extended = []
        for c in chains:
            for j in range(min(len(c), n+1)):
                part = [a+(j,) for a in c[:len(c)-j]]
                part += [c[-j-1]+(i,) for i in range(j+1, n+1)]
                extended.append(part)
        chains = extended
    allpoints = list(product(*(range(n+1) for n in lengths)))
    assert sorted(p for c in chains for p in c) == allpoints
    assert len(chains) == sum(sum(p) == sum(lengths)//2 for p in allpoints)
    for c in chains:
        assert sum(c[0])+sum(c[-1]) == sum(lengths)
        for p, q in zip(c, c[1:]):
            assert sum(q)-sum(p) == 1 and all(a <= b for a,b in zip(p,q))
    return len(chains)


def toric_pages():
    """Recover the four lists of attachments and orders of the discriminant."""
    from ktheory import boundary
    from sympy import discriminant

    for d, rho, *_ in table():
        if d < 6:
            continue
        # Start with a square of side two, cut one or both opposite vertices.
        points = list(product((-1, 1), repeat=2))
        for sign in range(8-d):
            k = 1-2*sign
            points.remove((k, k))
            points.extend([(0, k), (k, 0)])
        active = boundary(torus(d, rho))
        assert set(active) == set(points)
        assert all(r == (1, 1) for r in active.values())
        orders, nodes = visible(d, rho)
        n = 3 if (d, rho) == (6, 2) else 2
        assert orders == [1]*n and sum(e for i, j, e in nodes) == n

    u, v, t = x, y, Symbol("t")
    # A repeated eigenvalue in the pencil diag(0,u,v).
    assert (discriminant(t*(t-u)*(t-v), t) - u**2*v**2*(u-v)**2).expand() == 0
    # The binary determinant of the two slices in format (2,2,2).
    # Retain degree two even when a diagonal slice has rank one.
    q = Matrix.diag(u, t*v).det()
    assert q.diff(t)**2 - 4*q.coeff(t, 0)*q.coeff(t, 2) == (u*v)**2
    quad = Matrix([[0, u, 0, 0], [u, 0, 0, 0], [0, 0, 0, v], [0, 0, v, 0]])
    assert quad.det() == u**2*v**2


def pentagonal_page():
    """Plücker slices, lattice normals and the local choices for degree five."""
    from ktheory import boundary
    from sympy import symbols
    a, b, c, e, g, v, r, s, t, h = symbols('a b c e g v r s t h')
    p = dict(zip(combinations(range(5), 2),
                 [r*v, a, b, s*v, -h*b, c, e, t*v, g, -h*a]))
    rel = [p[i, j]*p[k, l]-p[i, k]*p[j, l]+p[i, l]*p[j, k]
           for i, j, k, l in combinations(range(5), 4)]
    assert rel == [r*t*v**2-a*c-h*b**2, r*v*g-a*e-h*b*s*v,
                   -r*v*h*a-b*e+s*v*c, -h*a**2-b*g+s*t*v**2,
                   h**2*a*b-c*g+e*t*v]
    for chart, coords, eq in [
        ({a: 1, c: r*t*v**2-h*b**2, e: r*v*g-h*b*s*v},
         (b, g), b*g-t*s*v**2+h),
        ({b: 1, g: t*s*v**2-h*a**2, e: s*v*c-h*a*r*v},
         (a, c), a*c-t*r*v**2+h)
    ]:
        ideal = groebner([eq], *coords, v, h, r, s, t)
        assert all(ideal.reduce(f.xreplace(chart))[1] == 0 for f in rel)
        assert any((f.xreplace(chart)+eq).expand() == 0 for f in rel)
    vertices = [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)]
    corners = {}
    for i, point in enumerate(vertices):
        u = Matrix(vertices[i-1])-Matrix(point)
        w = Matrix(vertices[(i+1) % 5])-Matrix(point)
        length = abs(u.row_join(w).det())
        assert u+w == -length*Matrix(point)
        corners[point] = (int(length), 1)
    assert corners == boundary(torus(5, 1))
    assert sum(n for n, _ in corners.values()) == 7

    choices = list(product(range(5), product((0, 1), repeat=3)))
    def admitted(order):
        return {(j, v) for j, v in choices if v[:2] != (1-order[j], order[j])}
    for order in product((0, 1), repeat=5):
        family = admitted(order)
        other = admitted(tuple(1-k for k in order))
        assert len(family) == 30 and len(family & other) == 20
        assert family | other == set(choices)
    print('Degree 5: Plücker charts, seven attachments, 40 choices in 32 orders.')


def disk_shifts(radius=12):
    """Each nonzero entry is one Hom generator in the periodic quotient."""
    def hom(a, b, i):
        return {(s % 2, t % 2) for s in a for t in b
                if s-t >= i and (s-t-i) % 2 == 0}

    tested = 0
    for r in range(-radius, radius+1):
        for d in range(1, 2*radius+1, 2):
            a = (r, r+d)
            assert (len(hom(a, a, -1)) == 2) == (d == 1)
            if d == 1:
                assert hom(a, a, 1) == {((r+1) % 2, r % 2)}
            tested += 1
        for s in range(-radius, radius+1):
            source, target = (r, r+1), (s, s+1)
            # The other input has dimensions 0,1,2 in negative, zero,
            # positive degrees. In degree zero its image is the diagonal.
            complementary = (
                len(hom(source, target, 0)) == 1 and
                all(len(hom(source, target, i)) == (2 if i < 0 else 0)
                    for i in range(-2*radius-3, 2*radius+4) if i))
            assert complementary == (s == r+1)
            tested += 1
    return tested


def pentagonal_cover(h):
    square = set(product(range(h+1), repeat=2))
    cube = set(product(range(h+1), repeat=3))
    columns = set()
    covered = set()
    n = 0
    for path in paths(h, h):
        # Independent criterion: in each adjacent local chart compare
        # the two exponent pairs after removing the common monomial.
        cells = set(path)
        impossible = {a for a in square if any(
            (a[0]-b[0])*(a[1]-b[1]) < 0 for b in path)}
        assert cells == square-impossible
        family = {a for a in cube if a[:2] in cells}
        assert len(family) == (2*h+1)*(h+1)
        assert len({(a, b) for a, b, _ in family if a+b == h}) == 1
        if len({a for a, b in cells if (a, b+1) in cells}) == 1:
            columns.add(path[h])
            covered |= family
        n += 1
    assert len(columns) == h+1 and covered == cube
    assert n == comb(2*h, h)
    return n


def common_prefix(h):
    """A reduced path to every word through each prescribed initial set.
    Group targets by that set. Disjoint inversions certify all pairs at once.
    """
    words = [tuple(i if a > i else h+j for (i, j), (a, b) in zip(p, p[1:]))
             for p in paths(h, h)]
    starts = [tuple(k for i in range(h) for k in (i, h+i)),
              tuple(k for i in range(h) for k in (h+i, i))]
    checked = 0
    for root in starts:
        pos = {b: i for i, b in enumerate(root)}

        def inversions(w):
            return {(b, c) for c, b in combinations(w, 2) if pos[b] < pos[c]}

        for a, b in product(range(h+1), repeat=2):
            first = set(range(a)) | set(range(h, h+b))
            k = a+b
            pivot = tuple(sorted(root, key=lambda i: i not in first))
            left = inversions(pivot)
            assert all(i not in first and j in first for i, j in left)
            targets = [w for w in words if set(w[:k]) == first]
            assert len(targets) == comb(k, a)*comb(2*h-k, h-a)
            for w in targets:
                inside = inversions(w[:k]) | inversions(w[k:])
                assert not left & inside and inversions(w) == left | inside
                # Powers of q,r on the common orbit of the two resolutions.
                assert (sum(i < h for i in w[:k]), sum(i >= h for i in w[:k])) == (a, b)
            checked += len(targets)**2
    return checked


def point_charts(h, n):
    """Thimbles Theorem 1.9: individual orbits vs. simultaneous charts."""
    seqs = list(map(tuple, paths(h, h)))
    edges = [(0, 1), (0, 1)] if n == 2 else [(0, 1), (1, 2), (0, 2)]
    vectors = list(product(range(h+1), repeat=n))
    incidence = [{path: {v for v in vectors if (v[i], v[j]) in path} for path in seqs}
                 for i, j in edges]
    for (i, j), patterns in zip(edges, incidence):
        for path, good in patterns.items():
            assert len(good) == (2*h+1)*(h+1)**(n-2)
            assert {(v[i], v[j]) for v in good} == set(path)
    def orbit_key(v):
        return min(tuple(sorted(v)), tuple(sorted(h-i for i in v)))

    keys = {v: orbit_key(v) for v in vectors}
    needed = set(keys.values())
    mid = n*h//2
    assert sum(sum(v) == mid for v in vectors) == symmetric_box([h]*n)
    # Even infinitely many equivalences with a fixed target can use
    # only the permutations and simultaneous complements of this chain.
    total = simultaneous = 0
    for words in product(seqs, repeat=n):
        good = set.intersection(*(patterns[path] for patterns, path in zip(incidence, words)))
        if n == 2:
            assert good == set(words[0]) & set(words[1])
        assert ({keys[v] for v in good} == needed) == (h == 1 and len(good) == n+1)
        # A full common chain meets every rank, hence comes from a total order.
        assert len({sum(v) for v in good}) == len(good)
        if len(good) == n*h+1:
            chain = sorted(good, key=sum)
            assert all(all(i <= j for i, j in zip(v, w)) for v, w in zip(chain, chain[1:]))
            simultaneous += 1
        total += 1
    assert simultaneous == factorial(n*h)//factorial(h)**n
    return total, simultaneous


def signed_crossings(limit=128):
    """Thimbles §§30--31. Check the graded dimensions from the layers.
    Pair the result with an independent count of the two perturbed branches.
    """
    layers = {0: 1, -1: 1}
    for d in range(1, limit+1):
        ranks = Counter()
        for i, multiplicity in layers.items():
            for j in range(3):
                ranks[i+j+1] += multiplicity*comb(2, j)
        expected = Counter(j-v for j in range(4) for v in range(d)
                           for _ in range(comb(3, j)))
        assert ranks == expected and sum(ranks.values()) == 8*d
        assert min(ranks) == 1-d and max(ranks) == 3
        if d % 2 == 0:
            # Angles in eighths of a turn, vertical lines each half-turn.
            u = d//2
            counts = [sum(k % 4 == 0 for k in range(a+1, b))
                      for a, b in [(1, 8*u-1), (3, 8*u+5)]]
            assert counts == [2*u-1, 2*u+1]
            assert 4*sum(counts) == sum(ranks.values())
        layers = {0: 1, -1: 2, **{i-1: m for i, m in layers.items() if i < 0}}


def check_charts(d, rho):
    v, edges = visible(d, rho)
    if d <= 3:
        assert v == [{1: 6, 2: 4, 3: 3}[d]] and not edges
        return v[0]+1, v[0]+1, 1
    assert len(edges) == (3 if (d, rho) == (6, 2) else 1)
    assert all(e == (1 if d == 4 or d == 5 or (d, rho) == (6, 2) else 2)
               for i, j, e in edges)
    orders = [v[i] for i in sorted({a for e in edges for a in e[:2]})]
    assert orders == [2, 2] if d == 4 else all(r == 1 for r in orders)
    for h in range(1, 11):
        m = [r*h for r in orders]
        width = symmetric_box(m)
        if len(m) == 2:
            assert width == m[0]+1
        else:
            assert width == (3*(h+1)**2+1)//4
    return (prod(r+1 for r in v),
            (sum(orders)+1)*prod(r+1 for r in v)//prod(r+1 for r in orders),
            symmetric_box(orders))


if __name__ == "__main__":
    expected = [(16173039960000, 16173039960000, 7, 7, 1),
                (16537500, 16537500, 5, 5, 1), (27000, 27000, 4, 4, 1),
                (486, 486, 9, 5, 3), (32, 30, 8, 6, 2), (8, 6, 8, 4, 3),
                (4, 2, 4, 3, 2), (4, 2, 4, 3, 2), (4, 2, 4, 3, 2)]
    print("d rho   proper  projective  charts  on-one  minimum")
    local = set()
    rows = list(table())
    assert len(rows) == len(expected)
    for (d, rho, *_), ref in zip(rows, expected):
        m, pairs = data(d, rho)
        local |= {tuple(sorted((m[i], m[j]))) for i,j in pairs}
        total = prod(comb(m[i]+m[j],m[i]) for i,j in pairs)
        count = total if d <= 4 else 2**len(m)-2
        ans = (total, count, *check_charts(d, rho))
        assert ans == ref, (d, rho, ans)
        print(d, rho, *ans)
        assert count == traces(m, pairs)
        if d >= 5 and len(m) <= 3:
            for h in range(1, 6):
                assert traces([h]*len(m), pairs) == factorial(h*len(m))//factorial(h)**len(m)
    for m, n in local:
        check_local(m, n)
    print("Local words, degrees and boxes checked.")
    print("Maximal separated local choices, 1<=m<=n<=6:",
          sum(separated_opens(m, n) for n in range(1, 7) for m in range(1, n+1)))
    levels = sum(check_levels(m, n) for m, n in sorted(local | {(i, 0) for i in range(1, 7)}))
    print("Regular local level coordinates for winding 1..16:", levels)
    counts = [flop_defects(h) for h in range(1, 5)]
    print("Flop transport (ordered pairs, edges tested):", counts)
    toric_pages()
    pentagonal_page()
    print("Disk shift and Hom tests:", disk_shifts())
    print("Degree five, local words through h=7:",
          [pentagonal_cover(h) for h in range(1, 8)])
    signed_crossings()
    print("Signed crossings, layers through 128 and intersection counts through 64 turns.")
    print("Prefix comparisons, h<=5:", sum(common_prefix(h) for h in range(1, 6)))
    for n, stop in [(2, 5), (3, 3)]:
        print("Independent vs. global orders at", n, "nodes:",
              [point_charts(h, n) for h in range(1, stop+1)])
