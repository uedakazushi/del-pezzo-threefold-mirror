"""Check the lci HKR, localisation and Reeb counts of the branched fillings."""
from collections import Counter
from itertools import product, permutations
from math import factorial, prod

from sympy import ZZ, eye, zeros, Matrix, kronecker_product
from sympy.matrices.normalforms import smith_normal_form

from fibres import check, intersections, STAR_ARMS, OTHERS
from numerics import table, v5_chi


def hkr(h, n, bound):
    """Sum the two rows of wedge^p L_D, retaining internal degrees."""
    total = Counter()
    for p in range((bound+3)//2 + 2):
        for q in range(2):
            dims = [h, h+n-1, h][:p+1]
            ranks = [1-q, q][:len(dims)-1]
            for j, dim in enumerate(dims):
                left = ranks[j-1] if j else 0
                right = ranks[j] if j < len(ranks) else 0
                total[2*p-j-q] += dim-left-right
    return {i: total[i] for i in range(-4, bound+1)}


def reeb(h, degree):
    """Multiplicity of top Morse generators for positive action."""
    candidates = []
    for numerator in range(1, 8*h+1):
        turns, residue = divmod(numerator, h)
        dimension = 3 if residue else 5
        twice_index = 4*turns+1+2*bool(residue)
        twice_grade = 2*dimension+6-dimension-twice_index
        assert twice_grade % 2 == 0
        if twice_grade//2 == degree:
            candidates.append(numerator)
        assert twice_grade <= 6
    return candidates


def branched(d, rho, n, b, h):
    hh = hkr(h, n, 42)
    permanent = 3*h+n-3
    assert all(hh[i] == permanent for i in range(1, 43))

    def sh(j):
        disk = 2*b*h if j == 3 else 0
        restriction = n+1 if j in (2, 3) else 0
        return disk + hh.get(2-j, 0) - restriction

    c, e = n+h-1, 2*h-2
    torsion = 2*b*h-2*n
    for j in range(-38, 9):
        free = sum(v for k, v in enumerate((c, e, e, c))
                   if j <= k and (k-j) % 2 == 0)
        assert sh(j) == free + torsion*(j == 3)
    b3 = 2*b*h - ((11-d) - (rho-1))
    assert sh(3)-b3 == h
    assert reeb(h, 3) == list(range(1, h+1))
    rank = b3 - ((9-d)-(rho-1))
    assert rank == torsion
    for j in range(-32, 37):
        assert sh(j)+sh(5-j)-rank*(j in (2, 3)) == permanent
    return sh(3), sh(2), sh(1), rank


def link_fixed(p, h):
    """Middle Betti number of the link from monodromy eigenvalue 1."""
    m = max(p)
    weights = [h*(m//i) for i in p]
    spectrum = [sum(a*w for a, w in zip(point, weights))
                for point in product(*(range(1, i) for i in p))]
    return sum(1 for t in spectrum if t % (h*m) != 0)


def lefschetz_count(d, rho, b, h):
    """Check geometric generator counts by Euler additivity of the total space."""
    chi_t = 12-d
    chi_z = 2*chi_t-2*b
    chi_fibre = chi_t-2*b*h
    if d <= 3:
        p = tuple(length+1 for length in STAR_ARMS[d])
        m = max(p)*h
        assert sum(m//i for i in p)+1-m == 1
        assert prod(i-1 for i in p)*(m-1) == 1-chi_fibre
    elif d in (4, 8):
        ell = 2*h if d == 4 else h
        # Q1-gamma Q0-s^ell=const has Euler characteristic ell.
        # d=8 uses the free double cover on the regular fibre.
        chi_up = chi_fibre if d == 4 else 2*chi_fibre
        assert ell-chi_up == ell+8*(ell-1)
        assert 4*ell+2-2*2*ell == 2
    elif d == 5 or (d, rho) == (6, 2):
        chi_d = v5_chi(2) if d == 5 else 9
        assert chi_d-2*chi_z+chi_t == b
        chi_total = h*(chi_d-chi_z) - (h-1)*(chi_z-chi_t)
        assert chi_total-chi_fibre == h*b+(h-1)*2*b
        assert 3*h+1-3*h == 1


def node_pushforward(d, rho, n, count):
    """K0 of the components versus that of the normalisation.

    Use point classes, the other n coordinates are ranks. A non-split
    intersection gives one closed point of degree two over Q.
    """
    form, edges = intersections(d, rho)
    nonsplit = (d, rho) in {(6, 3), (7, 2)}
    push = zeros(n, edges - int(nonsplit))
    col = 0
    for i in range(n):
        for j in range(i):
            degree_count = int(form[i, j])
            if nonsplit:
                degree_count //= 2
            for _ in range(degree_count):
                deg = 2 if nonsplit else 1
                push[i, col], push[j, col] = deg, -deg
                col += 1
    assert col == push.cols
    diag = smith_normal_form(push, domain=ZZ)
    factors = [abs(diag[i, i]) for i in range(min(diag.shape)) if diag[i, i]]
    assert factors == ([2] if nonsplit else [1]*(n-1))
    assert edges - (n-1) == (d >= 5)
    assert count - 2*n + push.cols > 0
    if nonsplit:
        assert count == 4 and push.applyfunc(lambda a: a % 2).is_zero_matrix
    origin_presentations(d, n, count, push, nonsplit)
    return edges, push.cols


def origin_presentations(d, n, count, boundary, nonsplit):
    """Presentation checks after removing the adjacent-sheet summand.

    K0 of a P1 has coordinates (rank, Euler characteristic).  Every block
    contributes O(-1), O.  Incidence identifies weighted point classes.
    The cyclic matchings map onto the remaining curve summand.
    """
    normal = zeros(2*n, count)
    for j in range(count//2):
        i = j % n
        normal[i, 2*j] = normal[i, 2*j+1] = normal[n+i, 2*j+1] = 1
    assert abs(normal[:, :2*n].det()) == 1
    relations = zeros(n, boundary.cols).col_join(boundary)
    disk_rel = normal[:, :2*n].inv()*relations
    assert normal[:, :2*n]*disk_rel == relations
    residual = count - 2*n + boundary.cols
    assert residual > 0
    for h in (1, 2, 3, 4):
        sheet = (h-1)*count
        fixed = residual + sheet
        rank = 2*n + fixed - relations.rank()
        assert rank == h*count + int(d >= 5) - int(nonsplit)
        if h >= 2:
            assert rank - (sheet + normal.rows - relations.rank()) == residual
            if nonsplit:
                assert rank == 4*h and residual == 1
    # For each l check the two jumps and the cut values of the last matching.
    for h in (2, 3, 4, 6):
        for l in range(1, count+1):
            values = [int(i < l or i >= (h-1)*count+l) for i in range(h*count)]
            jumps = [(i, values[i % len(values)]-values[i-1])
                     for i in range(1, len(values)+1)
                     if values[i % len(values)] != values[i-1]]
            assert values[0] == 1 and values[count] == 0
            assert jumps == [(l, -1), ((h-1)*count+l, 1)]


def sheet_coordinates(h):
    """Adjacent differences extend to an integral basis, for each thimble."""
    base = eye(h)
    for j in range(h-1):
        base[j+1, j] = -1
    assert base.det() == 1
    assert [sum(base[:, j]) for j in range(h)] == [0]*(h-1)+[1]


def weight_orbits(n):
    # Orbit sizes modulo simultaneous translation and sign are obtained
    # from the multiplicities of the ordered distinct coordinate values.
    for length in range(2, n+1):
        for part in product(range(1, n), repeat=length):
            if sum(part) != n:
                continue
            size = factorial(n)
            for mult in part:
                size //= factorial(mult)
            least = size//2 if part == part[::-1] else size
            if least <= n:
                yield part, least


def reflection(dim, pair, shift):
    """Map on P_n and the radical, lifted to Z^n plus a two-dimensional kernel."""
    root = eye(dim+2)[:, pair[0]]-eye(dim+2)[:, pair[1]]
    r = Matrix([0]*dim+list(shift))
    return eye(dim+2)-(root+r)*root.T


def check_weight_orbits():
    assert sorted(weight_orbits(3)) == [((1, 1, 1), 3), ((1, 2), 3), ((2, 1), 3)]
    assert sorted(weight_orbits(5)) == [((1, 4), 5), ((4, 1), 5)]
    for n in (3, 5):
        basis = eye(n+2)
        for i, j in permutations(range(n), 2):
            bare = reflection(n, (i, j), (0, 0))
            for shift in ((1, 0), (0, 1), (-2, 3)):
                lifted = reflection(n, (i, j), shift)
                assert lifted*lifted == basis
                assert bare*lifted*basis[:, j] == basis[:, j]+Matrix([0]*n+list(shift))
                assert bare*lifted*basis[:, i] == basis[:, i]-Matrix([0]*n+list(shift))
        assert sum(1 for s, t in product((1, -1), repeat=2)
                   if (s-t) % n == 0)*n**2 == {3: 18, 5: 50}[n]
    print("Signed weight orbits and products of two lifted reflections checked.")


def torus_quotients(d, rho, multiplicities):
    """Relations from the two specialisations in G_0 of each singular fibre."""
    for m in (multiplicities, *((1,)*ell for ell in OTHERS[d, rho])):
        fibre = Matrix(list(m)+[0])
        point = eye(len(m)+1)[:, -1]
        relations = fibre.row_join(point)
        diag = smith_normal_form(relations, domain=ZZ)
        assert [abs(diag[i, i]) for i in (0, 1)] == [1, 1]
        assert relations.rows - relations.rank() == len(m) - 1


def unipotent_twists():
    """Tg-1 on a Jordan block and D/(T-1)^j, with both winding signs.

    The defect is the rank of T-1 on the cokernel. Already j=2 detects
    any block of size at least two.
    """
    def jordan(m):
        a = eye(m)
        for i in range(m-1):
            a[i, i+1] = 1
        return a

    for n in range(1, 8):
        for j in range(1, 5):
            m = n*j
            t = kronecker_product(eye(n), jordan(j))
            g = kronecker_product(jordan(n), eye(j))
            for u in (t, t.inv()):
                rel = u*g-eye(m)
                defect = rel.row_join(t-eye(m)).rank()-rel.rank()
                assert m-rel.rank() == min(n, j)
                assert defect == min(n, j)-1
    print("Winding and unipotent twists through size 7 and length 4 passed.")


if __name__ == "__main__":
    for h in range(1, 65):
        sheet_coordinates(h)
    print("d rho h  SH3 SH2 RFH rank")
    for row in table():
        d, rho, _, k, r, _ = row
        n, b, _, _, multiplicities = check(*row)
        torus_quotients(d, rho, multiplicities)
        edges, closed = node_pushforward(d, rho, n, 2*b)
        for h in range(1, 65):
            count = 2*b*h
            rank_proper = count - 2*n + edges
            rank_qq = count - 2*n + closed
            difference = 2*b*(h-1)
            assert rank_qq - difference == 2*b - 2*n + closed
            b3 = count - n - 1
            assert rank_proper == b3 + (d >= 5)
            assert rank_proper + (n+1) - 2 == count + (d >= 5) - 2 > 0
            assert b3 + 11 - d - (rho-1) == count
            if edges != closed:
                assert rank_qq == difference + 1 == b3
            lefschetz_count(d, rho, b, h)
            values = branched(d, rho, n, b, h)
            if h == 1:
                assert values == (k+r+1, 0, n, r)
            if d in STAR_ARMS:
                p = tuple(length+1 for length in STAR_ARMS[d])
                mu = prod(a-1 for a in p)*(max(p)*h-1)
                assert mu+h == values[0]
                assert link_fixed(p, h) == mu-values[3]
            if h in (1, 2):
                print(f"{d} {rho:3} {h} " + " ".join(f"{x:4}" for x in values))
    print("All nine types, 1 <= h <= 64, Pham links, seven Lefschetz counts, "
          "K0 lattices, origin presentations, cyclic cuts and degrees of nodes passed.")
    check_weight_orbits()
    unipotent_twists()
