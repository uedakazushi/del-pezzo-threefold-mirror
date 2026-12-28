"""Integral discriminant forms in the K3 computation. Requires SymPy."""
from math import prod

from sympy import Matrix, diag, eye, ones, zeros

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


if __name__ == "__main__":
    print("d rho rankNS detNS rankL detL")
    for d, rho, *_ in table():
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
        print(f"{d} {rho:3} {ns:6} {det:5} {rank:5} {fixed:4}")
