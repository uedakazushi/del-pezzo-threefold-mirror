"""Integral discriminant forms of the K3 and stopped-disk lattices. Requires SymPy."""
from math import prod

from sympy import Matrix, ZZ, diag, eye, ones, zeros
from sympy.matrices.normalforms import smith_normal_form

from fibres import OTHERS, intersections
from numerics import table


def A(n):
    """Negative definite A_n, n may be zero."""
    return Matrix(n, n, lambda i, j: -2 if i == j else int(abs(i-j) == 1))


def integral(matrix):
    return all(x.is_Integer for x in matrix)


def even(matrix):
    return integral(matrix) and all(matrix[i,i] % 2 == 0 for i in range(matrix.rows))


def certify(form, selected, glue, index, vectors, polar):
    """The columns of V map dual basis vectors to the opposite form."""
    P, V, g = Matrix(polar), Matrix(vectors), Matrix(glue)
    lift = form.inv()[:, selected]
    B = lift[selected, :]
    # The overlattice has the claimed order and is even.
    assert even(g.T*B*g)
    assert integral(index*lift*g)
    assert not any(integral(i*lift*g) for i in range(1, index))
    assert abs(form.det()) == abs(P.det())*index**2
    # Landing in H^perp, factoring by the relations, and preserving -q.
    assert integral(g.T*B*V)
    for col in (V*P).columnspace():
        assert any(integral(lift*(col-i*g)) for i in range(index))
    correction = V.T*B*V + P.inv()
    assert even(correction)
    return correction


def roots(d, rho):
    inter, _ = intersections(d, rho)
    mult, = inter.nullspace()
    j = list(mult).index(min(mult))
    return inter.minor_submatrix(j, j)


def check_forms(d, rho):
    if d <= 5:
        R = roots(d, rho)
        assert R.rows == 9-d and abs(R.det()) == d
        if d == 1:
            certify(diag(A(1), R, R), [0], [0], 1, [[1]], [[2]])
            return
        t = next(j for j in range(R.rows) if
                 (R.inv()[j, j]*d-(d-1)) % (2*d) == 0)
        certify(diag(A(d-1), R), [0, d-1+t], [1, 1], d,
                zeros(2, 0), zeros(0, 0))
        certify(diag(A(2*d-1), R, R), [0, 2*d-1+t, 2*d-1+t+R.rows],
                [2, 1, 1], d, [[1], [1], [0]], [[2*d]])
    elif d == 6:
        r, s = 5-rho, 6//(5-rho)
        M = diag(A(11), A(r-1), A(r-1), 2*A(s-1))
        selected = [0, 11, 11+r-1]+list(range(11+2*(r-1), M.rows))
        if rho == 2:
            C = certify(M, selected, [2, 1, 1, 2], 6,
                        [[1, 1], [1, 1], [0, 0], [1, -1]], [[2, 4], [4, 2]])
            assert C == Matrix([[-2, -1], [-1, -2]])
        else:
            C = certify(M, selected, [2, 1, 1, 2, 0], 6,
                        [[1, 1, -1], [0, 0, 1], [1, 1, 0], [-1, 1, 0], [1, 0, 1]],
                        2*(ones(3)-eye(3)))
            assert C == Matrix([[-2, -1, 1], [-1, -2, 1], [1, 1, -2]])
    elif d == 7:
        M = diag(A(13), A(1), A(1), -4)
        for j in (3, 13, 14):
            M[j, 15] = M[15, j] = 1
        C = certify(M, [0, 13, 14, 15], [0]*4, 1,
                    [[0, 1], [0, 0], [1, 0], [0, 1]], diag(4, -2))
        assert C == Matrix([[-2, -6], [-6, -22]])
    elif d == 8:
        certify(diag(A(15), A(1), A(1)), [0, 15, 16], [4, 1, 1], 4,
                [[2], [1], [0]], [[4]])


def plane_factors(C):
    """Exact simultaneous row and column reduction for these skew matrices.

    Split off any pair with pairing 1 up to sign. Large block Smith reduction
    can create extremely large intermediate integers. Compute Smith form
    only on the remaining small block.
    """
    B = [[int(x) for x in row] for row in C.tolist()]
    factors = []
    while B:
        unit = next(((i, j) for i, row in enumerate(B)
                     for j, e in enumerate(row) if abs(e) == 1), None)
        if unit is None:
            rest = smith_normal_form(Matrix(B), domain=ZZ)
            factors.extend(abs(int(x)) for x in rest.diagonal() if x)
            break
        i, j = unit
        s = B[i][j]
        rem = [a for a in range(len(B)) if a not in (i, j)]
        B = [[B[a][b] + s*(B[a][i]*B[j][b]-B[a][j]*B[i][b])
              for b in rem] for a in rem]
        factors += [1, 1]
    return [0]*(C.rows-len(factors))+factors


def check_turn(Q, order, A, inv):
    """Full left braid, the inverse disk twist, and supported push-pull."""
    n = len(order)
    e, p = (eye(2*n)[:, ::2], eye(2*n)[:, 1::2]-eye(2*n)[:, ::2])
    # First row per pair in this basis is O(-1), second row a point.
    pair = Matrix.hstack(e, p)
    q = Q.extract(order, order)
    assert q*ones(n, 1) == zeros(n, 1)
    # Move last block to first, repeating n times. Track its old labels.
    word = list(range(n))
    by_braid = eye(2*n)
    for _ in range(n):
        for j in reversed(range(n-1)):
            a, b = word[j:j+2]
            coeff = q[a, b]
            if coeff:
                for k in [2*b, 2*b+1]:
                    by_braid[2*a+1, k] += coeff
                    by_braid[2*a, k] -= coeff
                    by_braid[2*b+1, k] -= coeff
                    by_braid[2*b, k] += coeff
            word[j:j+2] = [b, a]
    assert word == list(range(n))
    assert by_braid*pair == Matrix.hstack(e+p*q, p)
    assert by_braid == eye(2*n)+inv.T*(A+A.T)
    assert by_braid == -inv*A.T
    assert (by_braid-eye(2*n))**2 == zeros(2*n)
    assert by_braid.T*A*by_braid == A


def check_quadratic_node(V, K, C, h):
    """Use the degree-two closed node instead of two rational nodes.

    In the rank and point basis, the two point classes differ by 2-torsion.
    K = ker V, and T cuts out the kernel of the extra parity row on K.
    The inclusion into the wrapped group is C.T*T in the Euler dual basis.
    """
    parity = Matrix([[int(i % 4 == 3) for i in range(V.cols)]])
    row = parity*K
    i = next(j for j, x in enumerate(row) if x % 2)
    T = eye(C.rows)
    for j in range(C.rows):
        T[i, j] = 2 if j == i else row[j] % 2
    assert T.det() == 2 and all(x % 2 == 0 for x in row*T)
    assert K.cols == 4*h - 3
    J = C.T*T
    # Compute the cokernel on G_0 by a separate small presentation.
    relations = Matrix([[h, 0, 0, 0], [0, h, h, 0], [0, 0, h, 2]])
    raw = [abs(int(e)) for e in smith_normal_form(relations, domain=ZZ).diagonal()]
    assert raw == ([2, h, h] if h % 2 == 0 else [1, h, h])
    if h <= 5:
        got = [abs(int(e)) for e in smith_normal_form(J, domain=ZZ).diagonal()]
        assert got == [1] * (C.rows - 1 - sum(x > 1 for x in raw)) + [
            x for x in raw if x > 1] + [0]
    restricted = T.T*C*T
    assert restricted == -restricted.T
    nonunit = ([2, 2] if h % 2 == 0 else []) + ([h, h] if h > 1 else [])
    assert plane_factors(restricted) == (
        [0] + [1]*(C.rows - 1 - len(nonunit)) + nonunit)
    # Geometric singularity K_0 / torsion with basis r and u_p.
    action = Matrix([[1, h], [0, -1]])
    if h % 2:
        change = Matrix([[-((h-1)//2), (h+1)//2], [1, -1]])
        block = Matrix([[0, 1], [1, 0]])
    else:
        change = Matrix([[1, -h//2], [0, 1]])
        block = diag(1, -1)
    assert abs(change.det()) == 1 and action*change == change*block


def check_axes(Q, V, A, inv, K, piv, free, tubes, h):
    """Integral restrictions of the exceptional blocks in section 30.

    b: L -> H^vee is the disk Euler pairing with the second entry in H.
    Split both this quotient and the boundary map over the integers.
    """
    n = Q.rows
    quotient = K.T*A.T
    lift = inv.T[:, free]
    boundary_lift = eye(V.cols)[:, piv]*V[:, piv].inv()
    assert quotient*lift == eye(K.cols) and integral(lift)
    assert V*boundary_lift == eye(n+1) and integral(boundary_lift)
    insertion = inv.T*V.T
    assert (quotient*insertion).is_zero_matrix
    # Restrict on the other chart, taking degrees on the fibre components.
    restriction = Q*V[:-1, :]
    assert (restriction*insertion).is_zero_matrix
    y_chart = restriction*lift
    assert y_chart*quotient == restriction
    assert (y_chart*quotient*K).is_zero_matrix
    assert K.cols-(n-1) == V.cols-2*n
    # The primitive kernel of the second restriction in G_0(hF):
    # fibre multiplicities and a point.  The image of J has index h^2.
    assert (Q*tubes[:-1, :]).is_zero_matrix
    assert (restriction*boundary_lift*tubes).is_zero_matrix
    j = list(tubes[:, 0]).index(1)
    projection = eye(n+1)[[j, n], :]
    assert projection*tubes == eye(2)
    image = V*insertion
    coordinates = projection*image
    assert tubes*coordinates == image
    factors = smith_normal_form(coordinates, domain=ZZ)
    assert [abs(factors[i, i]) for i in range(2)] == [h, h]
    # The chosen two classes have independent residues mod h, and their
    # multiples lift to H=ker V after subtracting the image of J.
    assert projection*V*boundary_lift*tubes == eye(2)
    adjust = insertion[:, [n, j]]*diag(1, -1)
    corrected = h*boundary_lift*tubes-adjust
    assert K*corrected[free, :] == corrected
    assert quotient*corrected == h*quotient*boundary_lift*tubes


def resolution_basis(Q, h=1):
    """Component weights, blowup order, length map, and Euler form."""
    n = Q.rows
    v, = Q.nullspace()
    delta = v/min(v)
    assert integral(delta)
    order = [j for j, m in enumerate(delta) for _ in range(int(m))]
    cols = [eye(n)[:, j].col_join(Matrix([e])) for j in order for e in (0, 1)]
    V = Matrix.hstack(*(cols*h))
    B = -V[:-1, :].T*Q*V[:-1, :]
    A = Matrix(B.rows, B.cols, lambda i, j: B[i,j] if i < j else int(i == j))
    assert A+A.T == B
    return delta, order, V, A


def check_disk(d, rho, h, N):
    """The ordered resolution pairs give a basis of the same disk lattice.

    V is the map to the component lengths and Euler characteristic on hF.
    Its kernel is computed with a unimodular minor, before taking Smith form.
    """
    Q, _ = intersections(d, rho)
    n = Q.rows
    delta, order, V, A = resolution_basis(Q, h)
    assert V.cols == N*h
    B = A+A.T
    block = zeros(n+1)
    block[:n, n], block[n, :n] = h*delta, -h*delta.T
    inv = A.inv()
    check_turn(Q, order*h, A, inv)
    assert V*inv.T*V.T == block
    # In section 11 use (rank, fibre degree) and normal circle first.
    # chi(P,C_j(-1)) = -degree_j(P), chi(P,pt) = rank(P).
    j = list(delta).index(1)
    r = eye(n+1)[:, n]
    e = -eye(n+1)[:, j]
    test = Matrix.hstack(r, e)
    z = -V.T*test
    # Trace on V_i of the classes from O, the components and a section.
    # The line bundle of a component has degree its intersection row.
    trace = Matrix.hstack(
        r, *(r-Q[:, i].col_join(Matrix([0])) for i in range(n)), r+e)
    evaluations = V.T*trace
    assert evaluations.rank() == n+1
    assert evaluations.rows - evaluations.rank() == 2*h*len(order) - n - 1
    J = -inv.T*z
    variation = inv*z
    tubes = Matrix.hstack(delta.col_join(Matrix([0])), r)
    assert V*variation == V*J == h*tubes
    assert J.T*A*J == variation.T*z == h*Matrix([[0, 1], [-1, 0]])
    # The total boundary twist is trivial on absolute cycles.
    assert (V*inv*B).is_zero_matrix

    piv = [2*order.index(j) for j in range(n)]+[1]
    free = [j for j in range(V.cols) if j not in piv]
    U = V[:, piv]
    assert abs(U.det()) == 1
    K = eye(V.cols)[:, free]-eye(V.cols)[:, piv]*U.inv()*V[:, free]
    assert (V*K).is_zero_matrix
    assert (K.T*evaluations).is_zero_matrix
    # The diagonal Hodge degrees for the kernel at x != 0, weight zero.
    assert K.cols == (h*len(order)-1) + (h*len(order)-n)
    check_axes(Q, V, A, inv, K, piv, free, tubes, h)
    C = K.T*A*K
    assert C == -C.T
    factors = plane_factors(C)
    k = n-1
    ell = N*h-2*k-2
    assert factors == [0]*k + ([1]*ell if h == 1 else [1]*(ell-2)+[h]*2)
    if (d, rho) in {(6, 3), (7, 2)}:
        check_quadratic_node(V, K, C, h)
    return ell


if __name__ == "__main__":
    print("d rho rankNS detNS rankL detL")
    for d, rho, a, k, r, N in table():
        R, others = roots(d, rho), OTHERS[d, rho]
        mw = 8-(d-1)-R.rows-sum(i-1 for i in others)
        mc = (2 if d <= 4 else 1)+len(others)
        ns = 22-mc
        det = 2**(1+mw)*abs(int(R.det()))*prod(others)
        rank = ns-sum(i-1 for i in others)
        fixed = det*2**(ns-rank)//prod(others)
        assert ns == 2+(2*d-1)+2*(R.rows+sum(i-1 for i in others))+mw
        assert rank == 20-rho and mw == int(d == 7)
        assert fixed == ({(6, 3): 16, (7, 2): 8, (8, 1): 4}.get((d, rho), 2*d))
        check_forms(d, rho)
        upto = 12 if (d, rho) == (6, 3) else 3
        for h in range(1, upto+1):
            assert check_disk(d, rho, h, N) == r+(h-1)*N
        print(f"{d} {rho:3} {ns:6} {det:5} {rank:5} {fixed:4}")
