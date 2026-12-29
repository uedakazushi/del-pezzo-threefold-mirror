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


def quantum_units():
    """Products in §§4 and 26 at q=1, with H the half-anticanonical class.

    The relations are geometric inputs, not consequences of elimination.
    Also check the residual scheme with all divisors zero in the flag case.
    """
    a, b, c, q, s, epsilon = sp.symbols('a b c q s epsilon')
    flag = [a*a+b*b-a*b-q-s, a**3-q*(a+b), b**3-s*(a+b)]
    systems = [
        ('5', (a,), [a**4-11*a*a-1], a, 4),
        ('6 flag', (a, b), [g.subs({q:1, s:1}) for g in flag], a+b, 6),
        ('6 product', (a, b, c), [a*a-1, b*b-1, c*c-1], a+b+c, 8),
        ('7', (a, b), [a*b-1, (a-b)**3-b], 2*a-b, 6),
        ('8', (a,), [a**4-1], 2*a, 4),
    ]
    for name, xs, relations, h, n in systems:
        gb = sp.groebner(relations, *xs, domain=sp.QQ)
        # Enumerate the standard monomials by divisibility.
        leads = [g.LM().exponents for g in gb.polys]
        basis, todo = {}, {(0,)*len(xs)}
        while todo:
            m = todo.pop()
            if m in basis or any(all(u>=v for u,v in zip(m,r)) for r in leads):
                continue
            basis[m] = sp.prod(x**e for x, e in zip(xs, m))
            assert len(basis) <= n
            for j in range(len(xs)):
                todo.add(tuple(u+int(i==j) for i,u in enumerate(m)))
        assert len(basis) == n
        columns = []
        for f in basis.values():
            rem = sp.Poly(gb.reduce(sp.expand(f*h))[1], *xs)
            assert set(rem.as_dict()) <= set(basis)
            columns.append(sp.Matrix([rem.coeff_monomial(m) for m in basis]))
        det = sp.Matrix.hstack(*columns).det()
        assert det
        print(name, 'quantum det(H) =', det)
    assert flag[0].subs({a:0, b:0, q:1, s:1}) == -2
    # At q=1+epsilon and s=1 the flag relations cannot hold with
    # divisors reducing to zero modulo epsilon, even in characteristic 2.
    u, v = sp.symbols('u v')
    g = flag[0].subs({a:u*epsilon, b:v*epsilon, q:1+epsilon, s:1})
    assert sp.reduced(g, [epsilon**2], epsilon, u, v, modulus=2)[1] == epsilon


def tube_roots():
    """Generate the (-2)-classes in the orthogonal complement of -K_S."""
    from itertools import product
    from sympy.matrices.normalforms import smith_normal_form
    for degree, count in [(5, 20), (6, 8), (7, 2)]:
        r = 9-degree  # exceptional curves
        # 3x+sum e_i=0, sum e_i^2 = x^2+2; hence degree*x^2 <= 2*r.
        assert 2*r < 4*degree
        roots = [sp.Matrix((x,)+es) for x in [-1,0,1]
                 for es in product([-1,0,1], repeat=r)
                 if sum(es) == -3*x and sum(e*e for e in es) == x*x+2]
        assert len(roots) == count
        # Drop e_r to obtain integral coordinates on the primitive part.
        matrix = sp.Matrix.hstack(*roots)[:-1, :]
        snf = smith_normal_form(matrix, domain=sp.ZZ)
        assert matrix.rank() == r-int(degree==7)
        assert all(abs(snf[j,j]) == 1 for j in range(matrix.rank()))
        print(degree, 'roots =', count, 'primitive quotient rank =', r-matrix.rank())
        if degree > 5:
            alpha = sp.Matrix([1,-1,-1,-1] if degree==6 else [0,1,-1])
            form = sp.diag(1,*[-1]*r)
            pairings = [(v.T*form*alpha)[0] for v in roots]
            assert sp.gcd_list(pairings) == 2
            # The two ends give the roots above and the normal circles
            # at infinity, measured in the primitive coordinates and H_3(X_1).
            quotient = sp.diag(matrix, sp.Matrix([pairings]))
            normal = smith_normal_form(quotient, domain=sp.ZZ)
            assert sorted(abs(t) for t in normal.diagonal() if t) == \
                [1]*matrix.rank()+[2]
            assert quotient.rows-quotient.rank() == int(degree==7)
    # S_8 = P^1 x P^1, E=(2,2).
    v = sp.Matrix([1,-1])
    assert (v.T*sp.Matrix([[0,1],[1,0]])*v)[0] == -2


if __name__ == "__main__":
    quantum_units()
    tube_roots()
    for case in [(6, 2), (6, 3), (7, 2)]:
        check(*case)
