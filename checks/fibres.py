"""Exact intersection lattices and the two restriction maps in the Hodge calculation.

Run as 'python3 checks/fibres.py'.  Requires SymPy.
"""
from collections import Counter
from math import gcd, prod

from sympy import Matrix, eye, ones, zeros

from numerics import table


# Numbers of vertices, excluding the trivalent vertex.
STAR_ARMS = {1: (5, 2, 1), 2: (3, 3, 1), 3: (2, 2, 2)}
# Position-independent input for the finite fibres other than the chosen fibre.
# Each entry records a multiplicative Kodaira fibre by its subscript.
OTHERS = {
    (1, 1): (1,), (2, 1): (1,), (3, 1): (1,), (4, 1): (1,),
    (5, 1): (1, 1), (6, 2): (2, 1), (6, 3): (3, 1),
    (7, 2): (1, 1, 1), (8, 1): (1, 1),
}


def intersections(d, rho):
    if d <= 3:
        lengths = STAR_ARMS[d]
        n = 1 + sum(lengths)
        edges = []
        start = 1
        for length in lengths:
            edges += [(0, start)]
            edges += [(j, j + 1) for j in range(start, start + length - 1)]
            start += length
    elif d == 4:
        n = 6
        edges = [(0, 1), (0, 2), (0, 3), (1, 4), (1, 5)]
    else:
        n = {(5, 1): 5, (6, 2): 3, (6, 3): 2, (7, 2): 2, (8, 1): 2}[d, rho]
        edges = [(i, (i + 1) % n) for i in range(n)]  # two edges for I_2
    intersection = -2 * eye(n)
    for i, j in edges:
        intersection[i, j] += 1
        intersection[j, i] += 1
    return intersection, len(edges)


def check_hodge(d, rho, r, n, b):
    """Compare the polynomials, computing X and U with separate inputs."""
    # Entries of X are (degree, Hodge i, Hodge j, multiplicity).
    a = rho - 1
    x = [(0, 0, 0, 1), (1, 1, 1, 1), (2, 1, 1, a),
         (3, 2, 1, r // 2), (3, 1, 2, r // 2), (3, 2, 2, 2*(9-d)-a),
         (3, 3, 2, 1), (3, 2, 3, 1)]
    mirror = Counter()
    for s, i, j, e in x:
        mirror[3-i, 3+s-2*i, 3-s, i+j-s] += e
    # On U count Hodge-Tate classes before and after restriction to a
    # general line and a point. Each entry records (degree, type, ranks).
    u = [(0, 0, (1, 1, 1)), (2, 1, (9-d+b, 10-d+n-1, 1)),
         (2, 2, (1, 1, 0)), (3, 2, (10-d-n, 0, 0)),
         (3, 3, (1, 0, 0)), (4, 2, (b-n, 0, 0))]
    actual = Counter()
    relative = Counter()
    # V has one H^0, and in H^2 a K3 lattice minus I_(2d) plus top weight.
    for p, e in enumerate((1, 20-2*d, 1+1)):
        relative[p, 3-p] += e
    relative[0, 1] += 1
    for s, p, ranks in u:
        for h, (e, f) in enumerate(zip(ranks, ranks[1:] + (0,))):
            assert e >= f >= 0
            actual[p, s, 2*p-s, h] += e-f
        relative[p, s-p] += ranks[0]-ranks[1]
        relative[p, s-p+1] -= ranks[1]
    assert +actual == +mirror
    assert all(e >= 0 for e in relative.values())
    expected = Counter({(p, 3-p): e for p, e in enumerate((1, rho, rho, 1))})
    expected[1, 1] = expected[2, 2] = r // 2
    assert +relative == +expected
    # Jordan blocks on H^3(U,V) from ranks of powers, compared with
    # hard Lefschetz on H^even(Z).
    ranks = [sum(v for (p, q), v in relative.items() if p+q == 3),
             (11-d-n)+2, 2, 1, 0, 0]
    blocks = [ranks[i-1] - 2*ranks[i] + ranks[i+1] for i in range(1, 5)]
    assert blocks == [0, rho-1, 0, 1]


def check(d, rho, a, k, r, count):
    q, edges = intersections(d, rho)
    n = q.rows
    (v,) = q.nullspace()
    multiplicities = v / min(v)
    assert all(m.is_Integer and m > 0 for m in multiplicities)
    assert q * multiplicities == zeros(n, 1)
    b = int(sum(multiplicities))
    j = list(multiplicities).index(1)
    determinant = int((-q).minor_submatrix(j, j).det())
    assert determinant == (d if d <= 5 else n)
    assert 2 * b == count and n - 1 == k and 2 * (b - n) == r
    fibres = OTHERS[d, rho]
    # Euler characteristic of the compact rational elliptic surface, then
    # torsion length, including the smooth ramification point in degree 7.
    assert d + 2 * n - edges + sum(fibres) == 12
    assert sum(ell - 1 for ell in fibres) + int(d == 7) == a
    assert (d - 1) + (n - 1) + a == 8

    # R records every repeated component in the order of the blow-ups.
    positions = [i for i, m in enumerate(multiplicities) for _ in range(int(m))]
    restriction = Matrix([list(eye(n).row(i)) for i in positions])
    section = eye(n).col(j)
    assert (restriction * q.row_join(section)).rank() == n
    classes = q * restriction.T
    assert classes * ones(b, 1) == zeros(n, 1)
    # (v,lambda) -> (v, v + sum lambda_l [C_l]); quotient by the
    # multiplicity relation on v and the diagonal relation on lambda.
    two_charts = q.row_join(zeros(n, b)).col_join(q.row_join(classes))
    assert two_charts.rank() == 2 * (n - 1)
    assert (n + b) - 2 - two_charts.rank() == b - n

    if d <= 3:
        p = tuple(length + 1 for length in STAR_ARMS[d])
        m = max(p)
        weights = [m // pi for pi in p]
        assert sum(weights) == m and m * prod(pi - 1 for pi in p) == count
        assert all(gcd(weights[i], weights[i - 1]) == 1 for i in range(3))
        assert prod(pi**wi for pi, wi in zip(p, weights)) == [432, 64, 27][d - 1]
    check_hodge(d, rho, r, n, b)
    return n, b, determinant, b - n, tuple(map(int, multiplicities))


if __name__ == "__main__":
    print("d rho n  b det b-n  multiplicities")
    for row in table():
        n, b, det, diff, multiplicities = check(*row)
        print(f"{row[0]} {row[1]:3} {n} {b:2} {det:3} {diff:3}  {multiplicities}")
