"""Test K-theory lattice calculations from the Laurent polynomials (SymPy)."""
from itertools import product
from math import comb, gcd

from sympy import Matrix, Poly, ZZ, eye, factor_list, kronecker_product, zeros
from sympy import cancel, discriminant, symbols
from sympy.matrices.normalforms import smith_normal_form

from fibres import intersections
from numerics import table
from pencils import x, y
from periods import torus


def smith(matrix):
    return [abs(int(t)) for t in smith_normal_form(matrix, domain=ZZ).diagonal() if t]


def face(poly, u, v):
    value = min(u*i + v*j for i, j in poly)
    edge = sorted((i, j) for i, j in poly if u*i + v*j == value)
    return value, edge


def boundary(poly):
    """Recover all primitive inward normals using pairs of exponents."""
    rays = {}
    for (i, j), (r, s) in product(poly, repeat=2):
        length = gcd(i-r, j-s)
        if not length:
            continue
        u, v = (s-j)//length, (i-r)//length
        val, edge = face(poly, u, v)
        if len(edge) == 1:
            continue
        m = len(edge)-1
        assert [poly[t] for t in edge] == [comb(m, k) for k in range(m+1)]
        assert gcd(edge[-1][0]-edge[0][0], edge[-1][1]-edge[0][1]) == m
        assert val < 0 and m % val == 0
        rays[u, v] = (m//(-val), -val)
    return rays


def plane_classes(d, rows, val, q, mult, expected_rank, count):
    """Test (11.2) of thimbles.tex including all integral indices.

    The page basis here uses strict transforms. A total transform is
    a tail of ones in this basis. On the exceptional part of K_0 a line
    of the j-th prefix has the rank/degree pairs of all j restrictions,
    with opposite sign and up to pullback from the base.
    """
    from random import Random
    rng = Random(1000*d + count)
    omitted = {(1, 1, 1)} if d == 8 else {(1, 0, 1), (0, 1, 1)}
    tails = Matrix.hstack(*(Matrix([int((s, t) == (u, v) and m >= j)
                                    for s, t, m in rows])
                            for u, v, j in rows if (u, v, j) not in omitted))
    assert tails.cols+1 == 11-d+int(d == 8)
    assert smith(val.row_join(tails)) == [1]*len(rows)

    for h in range(1, 5):
        word = [i for i, m in enumerate(mult) for _ in range(h*m)]
        r, n = len(word), len(mult)
        # Construct the balanced ruled surface of Theorem 1.3.
        for i, m in enumerate(mult):
            if h*m < 2:
                continue
            others = [c for c in word if c != i and q[c, i]]
            selected = []
            for c in sorted(others, key=lambda c: -q[c, i]):
                selected.append(c)
                if sum(q[k, i] for k in selected) >= 2:
                    break
            assert sum(q[k, i] for k in selected) == 2
            assert all(selected.count(k) <= word.count(k) for k in selected)
        for trial in range(3):
            if trial:
                rng.shuffle(word)
            # Use the untwisted exceptional basis. In degree position j
            # the -F_(j-1) twist contributes the negative prefix pairing.
            degree = [-sum(int(q[k, c]) for k in word[:j])
                      for j, c in enumerate(word)]
            def prefix(j, i=None):
                return [v for s, c in enumerate(word) for v in
                        ((1, degree[s]+int(i == c)) if s < j else (0, 0))]
            # Classes of the removed divisor: ranks, then degrees.
            relations = [prefix(r)] + [
                [v for c in word for v in (0, int(c == i))] for i in range(n)]
            lines = [prefix(j) for j in range(1, r)]
            lines.extend(prefix(j+1, c) for j, c in enumerate(word) if c in word[j+1:])
            assert len(lines)+tails.cols+1 == expected_rank+h*count+int(d == 8)
            assert len(relations)+len(lines) == 2*r
            assert smith(Matrix(relations+lines)) == [1]*(2*r)


def compute(d, rho, a, k, b3, count):
    p = torus(d, rho)
    rays = boundary(p)
    numerator = sum(c*x**(i-min(i0 for i0, j0 in p))*y**(j-min(j0 for i0, j0 in p))
                    for (i, j), c in p.items())
    # The factors correspond to the strict transforms meeting the open torus.
    factors = [(Poly(f, x, y).as_dict(), m) for f, m in factor_list(numerator)[1]]
    multiplicities = [m for f, m in factors]
    rows = []
    for (u, v), (length, order) in sorted(rays.items()):
        for j in range(1, length+1):
            rows.append((u, v, j))
            assert (j*j*u*v+j*(u-v)+j) % 2 == 0
            if j < length:
                multiplicities.append((length-j)*order)
    c = len(rows)
    assert c == 12-d and 2*sum(multiplicities) == count
    val = Matrix([(j*u, j*v) for u, v, j in rows])
    assert smith(val) == [1, 1+int(d == 8)]
    q, _ = intersections(d, rho)
    n = q.rows
    assert len(multiplicities) == n == k+1
    assert count == 2*n+b3
    (z,) = q.nullspace()
    assert sorted(z/min(z)) == sorted(multiplicities)
    plane_classes(d, rows, val, q, [int(x) for x in z/min(z)], a, count)
    dets = {(-q.minor_submatrix(i, i)).det() for i in range(n) if z[i] == min(z)}
    assert dets == {([0, 1, 2, 3, 4, 5][d] if d <= 5 else n)}
    # Pair each D_j with each component C_i.  Every nontrivial face of
    # a reduced torus factor has length one and meets just the first D_j.
    degrees = zeros(n, c)
    for col, (u, v, j) in enumerate(rows):
        for r, (f, _) in enumerate(factors):
            edge = face(f, u, v)[1]
            assert len(edge) in (1, 2)
            if len(edge) == 2:
                assert gcd(edge[1][0]-edge[0][0], edge[1][1]-edge[0][1]) == 1
                assert f[edge[0]] == f[edge[1]]
                degrees[r, col] = int(j == 1)
    r = len(factors)
    for col, (u, v, j) in enumerate(rows):
        if j < rays[u, v][0]:
            degrees[r, col] = -2
            degrees[r, col+1] = 1
            if j > 1:
                degrees[r, col-1] = 1
            r += 1
    assert r == n and degrees*val == zeros(n, 2) and smith(degrees) == [1]*n
    # Present K_0(Y) by a rank and c boundary generators modulo val.
    # Use the unshifted J, since line bundle shears are unimodular.
    restriction = zeros(count, c+1)
    r = 0
    for i, m in enumerate(multiplicities):
        for _ in range(m):
            restriction[r, 0] = 1
            restriction[r+1, 1:] = degrees[i, :]
            r += 2
    rel = zeros(1, 2).col_join(val)
    assert restriction*rel == zeros(count, 2)
    assert smith(restriction) == [1]*(n+1)
    for h in range(1, 5):
        tau = zeros(h)
        for i in range(h):
            tau[(i+1) % h, i] = 1
        cyclic = kronecker_product(eye(h)-tau, eye(c+1))
        block = cyclic.col_join(kronecker_product(eye(h), restriction))
        presentation = block.row_join(kronecker_product(eye(h), rel).col_join(zeros(h*count, 2*h)))
        diag = smith(presentation)
        assert presentation.rows-len(diag) == h*count+a
        assert [s for s in diag if s > 1] == ([2] if d == 8 else [])
    print(d, rho, c, smith(val), n, dets.pop(), count+a)


def double_deck(h, e):
    """Use Q=(D+L)/graph(1-tau), with D=(1-eta)L and L=Z[G]."""
    # Read tau and eta off the group law in the basis (1,tau,...;eta,...).
    eta = zeros(2*h)
    tau = zeros(2*h)
    for i in range(2*h):
        eta[(i+h) % (2*h), i] = 1
        shift = e*h if i % h == h-1 else 0
        tau[(i//h*h + (i+1) % h + shift) % (2*h), i] = 1
    delta = eye(h).col_join(-eye(h))
    twist = (tau*delta)[:h, :]
    assert delta*twist == tau*delta
    # Quotient basis: signed D orbit, and lifts of the h cosets in L/D.
    rel = (eye(h)-twist).col_join(delta)
    lifts = eye(3*h)[:, :2*h]
    to_q = eye(2*h).row_join((eye(h)-twist).col_join(eye(h)))
    assert to_q*rel == zeros(2*h, h) and to_q*lifts == eye(2*h)
    assert smith(rel) == [1]*h
    te = to_q*Matrix.diag(-eye(h), eta)*lifts
    tt = to_q*Matrix.diag(twist, tau)*lifts
    assert te*te == eye(2*h) and tt**h == te**e and te*tt == tt*te
    # Recover the same action independently from the universal augmentation
    # ideal with C=Z[t,t^{-1}]-basis u=1-eta, v=t-1 and t^h=eta^e.
    shift_u = zeros(h)
    shift_v = zeros(h)
    for i in range(h):
        shift_u[(i+1) % h, i] = (-1)**e if i == h-1 else 1
        shift_v[(i+1) % h, i] = 1
    regular_e = Matrix.diag(-eye(h), eye(h))
    regular_e[:h, h:] = eye(h)-shift_u
    regular_t = Matrix.diag(shift_u, shift_v)
    if e:
        regular_t[:h, 2*h-1] = (eye(h)-shift_u)[:, 0]
    assert te == regular_e and tt == regular_t
    # Also impose eta=1 and t^h=1: one regular module and one Z/2.
    rel_cyclic = (te-eye(2*h)).row_join(tt**h-eye(2*h))
    assert smith(rel_cyclic) == [1]*(h-1)+[2]
    for s in (1, -1):
        assert smith(eye(2*h)+s*te) == [1]*(h-1)+[2]
    # Compare rational characters and test the short exact sequence
    # 0 -> Z -> Q -> augmentation ideal of Z[G] -> 0.
    regular = eye(2*h)
    quotient = eye(2*h)
    for j in range(h):
        assert quotient.trace() == regular.trace()
        assert (te*quotient).trace() == (eta*regular).trace() == 0
        regular = regular*tau
        quotient = quotient*tt
    aug_map = delta.row_join(tau-eye(2*h))*lifts
    assert aug_map*to_q == delta.row_join(tau-eye(2*h))
    assert aug_map*te == eta*aug_map and aug_map*tt == tau*aug_map
    assert smith(aug_map) == [1]*(2*h-1)
    (v,) = aug_map.nullspace()
    assert tt*v == te*v == v
    # The extension cocycle from a lift of g-1 counts crossings of the cut.
    # It suffices to check the two generators in the first argument,
    # then the cocycle identity determines all longer products.
    lift = zeros(2*h)
    for a in range(2):
        for i in range(h):
            lift[i, a*h+i] = -a
            for j in range(i):
                lift[h+j, a*h+i] = 1
    assert aug_map*lift == eye(2*h)-eye(2*h)[:, 0]*Matrix.ones(1, 2*h)
    kernel = Matrix([e]+[0]*(h-1)+[1]*h)
    assert aug_map*kernel == zeros(2*h, 1) and tt*kernel == te*kernel == kernel
    for action_base, action_lift in ((tau, tt), (eta, te)):
        label = list(action_base[:, 0]).index(1)
        step = label % h  # For h=1 the winding representative is 0 even for tau.
        defect = lift[:, label]*Matrix.ones(1, 2*h)
        defect += action_lift*lift-lift*action_base
        assert defect == kernel*Matrix([[(i % h+step)//h for i in range(2*h)]])
    # Every subgroup projects onto a cyclic subgroup of G/Gamma.
    # It either contains Gamma or is the graph of one of the lifts below.
    one = eye(2*h)
    for step in range(1, h+1):
        if h % step:
            continue
        r = h//step
        for a in (None, 0, 1):
            if a is not None and (e+a*r) % 2:
                continue
            gen = tt**step
            if a == 1:
                gen = gen*te
            norm = one
            for _ in range(1, r):
                norm = one+gen*norm
            coinv = gen-one
            if a is None:
                norm = norm*(one+te)
                coinv = coinv.row_join(te-one)
            invariants_rank = step if a is None else 2*step
            diag = smith(norm)
            rel_diag = smith(coinv)
            assert len(diag) == invariants_rank == 2*h-len(rel_diag)
            expected = [2] if a is None else []
            assert [c for c in diag if c != 1] == expected
            assert [c for c in rel_diag if c != 1] == expected


    if h <= 8:
        extra_pairing(h, e, tau, eta, twist, delta)


def extra_pairing(h, e, tau, eta, twist, delta):
    """Impose both axes and the node relation before simplifying any summand."""
    # V is the equal-rank sublattice of W=L^4 in coordinates
    # (O_1, O_2, p_1, p_2).  Tau and eta act by characters.
    one = eye(2*h)
    jmap = zeros(8*h, 7*h)
    jmap[:2*h, :2*h] = jmap[2*h:4*h, :2*h] = one
    jmap[4*h:8*h, 2*h:6*h] = eye(4*h)
    jmap[:2*h, 6*h:] = delta
    tv = Matrix.diag(tau, tau, tau, twist)
    assert jmap*tv == kronecker_product(eye(4), tau)*jmap
    # Normalization has one free orbit of nodes.
    node = zeros(4*h, h).col_join(eye(h)).col_join(eye(h))
    node = node.col_join(-eye(h)).col_join(-eye(h))
    psi = eta*tau.T
    yrel = kronecker_product(eye(4), one-psi).row_join(node)
    pres = (eye(7*h)-tv.T).col_join(jmap)
    pres = pres.row_join(zeros(7*h, 9*h).col_join(yrel))
    diag = smith(pres)
    free, torsion = (8, [h, h]) if h % 2 else (
        (4, [2, 2, 2*h, 2*h]) if e else (12, [h//2, h//2]))
    assert 15*h-len(diag) == free
    assert [i for i in diag if i > 1] == [i for i in torsion if i > 1]


def cyclic_pairing():
    """Two I_2 components with the two line bundle coordinates on each."""
    boundary = Matrix([[1, 1, 0, 0], [0, 0, 1, 1], [0, 1, 0, 1]])
    gram = boundary.T*Matrix([[2, -2, 0], [-2, 2, 0], [0, 0, 0]])*boundary
    a = Matrix(4, 4, lambda i, j: gram[i, j] if i < j else int(i == j))
    (kernel,) = boundary.nullspace()
    assert smith(boundary) == [1, 1, 1] and smith(kernel) == [1]
    for h in range(1, 17):
        upper = Matrix(h, h, lambda i, j: 1 if i < j else 0)
        form = kronecker_product(eye(h), a)+kronecker_product(upper, gram)
        # Kernel basis: a relation in the first sheet and (h-1) differences.
        basis = kernel.col_join(zeros(4*h-4, 1))
        differences = (-Matrix.hstack(*([eye(4)]*(h-1)))).col_join(
            eye(4*h-4)) if h > 1 else zeros(4, 0)
        basis = basis.row_join(differences)
        assert smith(basis) == [1]*(4*h-3)
        skew = basis.T*form*basis
        assert skew == -skew.T
        for index in (1, 2):
            restricted = skew.as_mutable()
            restricted[:, 0] = index*skew[:, 0]
            diag = smith(restricted)
            assert len(diag) == 4*h-4
            assert [i for i in diag if i != 1] == [
                i for i in (gcd(index, h), h, h) if i > 1]


def check_sign_and_edge():
    """Determinant of induction, parity in K2 and shift of a marked edge."""
    # On k[z,z^{-1}] with basis 1,w and w^2=z, multiplication by -w.
    # The sign intertwiner on the two sheets must anticommute with this map.
    z = x
    wneg = Matrix([[0, -z], [-1, 0]])
    invol = Matrix.diag(1, -1)
    assert wneg.det() == -z and wneg**2 == z*eye(2)
    assert invol*wneg*invol == -wneg
    # Bilinear Milnor symbols on -1, u, w, modulo
    # {t,t}={-1,t}, antisymmetry and the 2-torsion of {-1,t}.
    def symbol(a, b):
        i, j, k = a
        p, q, r = b
        return (i*p % 2, (i*q-p*j+j*q) % 2, (i*r-p*k+k*r) % 2, j*r-q*k)
    assert symbol((1, 0, 1), (1, -1, 1)) == symbol((1, 1, 0), (1, 0, 1))
    assert symbol((1, 1, 0), (1, -1, 2)) == symbol((1, 1, 0), (1, 0, 2))
    # The two edge positions may be exchanged at m=2.
    for m in range(2, 97):
        orbit = [{j, (j+1) % m} for j in range(m)]
        assert [j for j, edge in enumerate(orbit) if edge == orbit[0]] == (
            [0, 1] if m == 2 else [0])


def check_field_lattice():
    """Origin over a split or a quadratic node algebra for the two I_2 types."""
    for m in (1, 2):
        kernel_rank = 2//m
        # Four generators on the normalization: O_1, O_2, p_1, p_2.
        # The node has degree m on both branches. A point on the
        # first component and O_F project to (0,1),(1,0) in rank/degree.
        # The other direct summand is free. Vary the two lifts to it.
        relation = [0, 0, m, -m] + [0]*kernel_rank
        for lifts in product((-1, 0, 1), repeat=2*kernel_rank):
            curve = [1, 1, -2, 0] + list(lifts[:kernel_rank])
            point = [0, 0, 1, 0] + list(lifts[kernel_rank:])
            geom = [relation, [m*i for i in curve], [m*i for i in point]]
            pres = Matrix(geom).T
            factors = smith(pres)
            assert factors == [m, m, m]
            assert pres.rows-len(factors) == (3 if m == 1 else 2)
    # A nonsplit node on an integral genus-one curve. Normalization
    # gives 2(p-q), with p smooth and q the node. Keeping q matters.
    assert smith(Matrix([[2, -2]])) == [2]
    assert smith(Matrix([[2, -2], [1, 0], [0, 1]])) == [1, 1]


def check_residue_degree():
    """Distinguish a degree-two point upstairs from its rational base value."""
    p = torus(8, 1)
    g = sum(a*x**i*y**j for (i, j), a in p.items())
    section = Poly(cancel(y*(g.subs(x, 1)-5)), y)
    assert section.is_irreducible and section.discriminant() == 5
    assert section.as_expr() == y**2-3*y+1
    dx, dy = cancel(x**2*g.diff(x)), cancel(y**2*g.diff(y))
    assert dx == x**2-1 and dy == y**2-1
    critical_values = {g.subs({x: i, y: j}) for i, j in product((-1, 1), repeat=2)}
    assert critical_values == {-4, 0, 4} and 5 not in critical_values
    rays = boundary(p)
    assert all(z == (1, 1) for z in rays.values())
    assert sorted(i for i, j in rays) == [-1, -1, 1, 1]


def check_two_points():
    """Eliminate r from both moving probes. This does not test Floer theory."""
    a, b, c, d, e, s, t, u, z = symbols('a b c d e s t u z')
    poly6 = e*d*s**2 + (1-e-c*d)*s + c
    poly7 = s**2 - c*s + 1/d
    assert cancel((s + t - d*s*t).subs(t, c-e*s) - poly6) == 0
    assert cancel((1/d-s*t).subs(t, c-s) - poly7) == 0
    for poly, beta, special, disc, offdiag in (
            (poly6, b*z-1, -3, e*(e-4), c-e*s),
            (poly7, b*z-e, 5, 1+4/e, c-s)):
        sigma = -poly.coeff(s, 1)/poly.coeff(s, 2)-s
        assert cancel(poly.subs(s, sigma) - poly) == 0
        assert cancel(sigma.subs(s, sigma) - s) == 0
        assert cancel((sigma-offdiag).subs({c: -1, d: -1, e: 1})) == 0
        delta = discriminant(poly.subs({c: a/z-1, d: beta}), s)
        assert cancel(delta.subs({a: 0, b: 0}) - disc) == 0
        assert disc.subs(e, 1) == special
    assert cancel(discriminant(poly6, s) - ((c*d-1-e)**2-4*e)) == 0
    # Fibre of u(z)=(a/z-1)(bz-1) and its branch values.
    fib = cancel(z*((a/z-1)*(b*z-1)-u))
    assert cancel(discriminant(fib, z) - ((u-1-a*b)**2-4*a*b)) == 0
    # The second graph contains the exceptional line. Its local defining
    # equations differ by -c times the nonconstant transition coordinate t.
    assert cancel((t*x-c*t*y) - (-c*t)*(y-x/c)) == 0


def check_page_and_torsion():
    """Two pencils on dP6, and the only torsion term in the annulus test."""
    # l, e1, e2, e3 on the blow-up of P^2. The two projections of the
    # flag surface are l and the conic system through the three points.
    cup = -eye(4)
    cup[0, 0] = 1
    flag = Matrix([[1, 0, 0, 0], [2, -1, -1, -1]])
    prod = Matrix([[1, -1, 0, 0], [1, 0, -1, 0], [1, 0, 0, -1]])
    assert Matrix([[1, 1]])*flag == Matrix([[1, 1, 1]])*prod
    a2 = Matrix([[0, 1, -1, 0], [0, 0, 1, -1]])
    a1 = Matrix([[1, -1, -1, -1]])
    assert flag*cup*a2.T == zeros(2, 2) and prod*cup*a1.T == zeros(3, 1)
    roots = a2.col_join(a1)
    assert roots*cup*roots.T == Matrix([[-2, 1, 0], [1, -2, 0], [0, 0, -2]])
    assert smith(roots) == [1, 1, 1]
    # The 3-skeleton of the product of a circle with RP^3. The component
    # contributing torsion has one edge tensor RP^2 per sheet. Restrict
    # to the whole winding circle by summing all edge coefficients mod 2.
    assert smith(Matrix([[2], [2]])) == [2]
    for h in range(1, 49):
        one_turn = eye(h)[:, [(j+1) % h for j in range(h)]]
        relations = (one_turn-eye(h)).row_join(2*eye(h))
        total = Matrix([[1]*h])
        assert smith(relations) == [1]*(h-1) + [2]
        assert all(v % 2 == 0 for v in total*relations)
        for b in range(1, h+1):
            if h % b:
                continue
            # One edge downstairs lifts to b edges, one upstairs to a
            # single edge under projection. Check the induced maps.
            base = h//b
            fiber = [j % base for j in range(h)]
            assert all(fiber[(j+1) % h] == (fiber[j]+1) % base for j in range(h))
            assert all(fiber.count(i) == b for i in range(base))
            assert sum(fiber[j] == 0 for j in range(h)) % 2 == b % 2
            assert sum(fiber[0] == i for i in range(base)) % 2 == 1


if __name__ == "__main__":
    check_page_and_torsion()
    print("Two dP6 pencils and the dP8 annular torsion test verified for h<=48.")
    check_residue_degree()
    print("Degree two over the rational value 5 on the degree-eight page verified.")
    check_field_lattice()
    print("Split and nonsplit presentation matrices at h=1 verified.")
    check_two_points()
    print("Both torus discriminants, branch polynomials and graph sign verified.")
    check_sign_and_edge()
    cyclic_pairing()
    print("Intersection cokernels for I_2 and index-two sublattices verified for h<=16.")
    print("d rho c Smith(V) n det free_rank_K0(U_1)")
    for row in table():
        compute(*row)
    print("Minimal line systems and balanced ruled surfaces verified for 1<=h<=4.")
    lattice = Matrix([(u, (u-v)//2) for u, v in sorted(boundary(torus(8, 1)))])
    assert smith(lattice) == [1, 1]
    for h, e in product(range(1, 25), range(2)):
        double_deck(h, e)
    print("Both degree-eight extra series: two-axis cokernels verified for h<=8.")
    print("Degree eight: deck modules and all subgroup norms verified for 1<=h<=24.")
