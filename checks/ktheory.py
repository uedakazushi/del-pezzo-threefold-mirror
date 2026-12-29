"""Test K-theory lattice calculations from the Laurent polynomials (SymPy)."""
from itertools import product
from math import comb, gcd

from sympy import Matrix, Poly, ZZ, eye, factor_list, kronecker_product, zeros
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


if __name__ == "__main__":
    print("d rho c Smith(V) n det free_rank_K0(U_1)")
    for row in table():
        compute(*row)
