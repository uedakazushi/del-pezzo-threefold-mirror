"""Compare the line correspondence on primitive degree two with the mirror.

The two inputs are the classical cup products and line families on Z, and
the Kodaira--Spencer numerator of a two-variable pencil.  No Floer counts
are assumed in computing either matrix.
"""
import sympy as sp

from pencils import invariants, polynomials, w
from periods import moments, torus


def intersection_data(degree, rho):
    # Q is the form (u, v) -> integral H u v. The incidence maps pull
    # divisor classes from each base of lines back to the universal curve.
    if (degree, rho) == (6, 2):
        q = sp.Matrix([[1, 2], [2, 1]])
        return q, sp.ones(2, 1), q**2
    if (degree, rho) == (6, 3):
        q = sp.ones(3, 3) - sp.eye(3)
        g = sp.zeros(3)
        for i in range(3):
            j, k = (i+1) % 3, (i+2) % 3
            # The base of the i-th family is P^1 x P^1.
            push = q.extract([j, k], range(3))
            g += push.T * sp.Matrix([[0, 1], [1, 0]]) * push
        return q, sp.ones(3, 1), g
    assert (degree, rho) == (7, 2)
    q = sp.diag(2, -1)
    # Lines through p and lines in the exceptional plane, respectively.
    push1 = sp.Matrix([[1, -1]]) * q
    push2 = sp.Matrix([[0, -1]])
    return q, sp.Matrix([2, -1]), push1.T * push1 + push2.T * push2


def check(degree, rho):
    q, h, g = intersection_data(degree, rho)
    assert (h.T * q * h)[0] == degree
    a = sp.Matrix.hstack(*(h.T * q).nullspace())
    qp, gp = a.T*q*a, a.T*g*a
    direct = qp.inv() * gp
    _, _, delta, ks = invariants(polynomials[degree])
    lam = moments(torus(degree, rho), 1)[1]
    # Removing the selected reducible fibre leaves one KS zero.
    assert delta.eval(lam) == 0 and ks.eval(lam) == 0
    while ks.eval(lam) == 0:
        ks = ks.exquo(sp.Poly(w-lam, w))
    roots = sp.roots(ks.as_expr(), w)
    assert len(roots) == 1
    root, mult = next(iter(roots.items()))
    assert mult == rho - 1
    assert (delta.eval(root) != 0) == (degree == 7)
    mirror = (lam - root)*sp.eye(rho-1)
    assert direct == mirror
    print((degree, rho), 'Q on A =', qp, 'GW =', gp, 'B =', direct)


if __name__ == "__main__":
    for case in [(6, 2), (6, 3), (7, 2)]:
        check(*case)
