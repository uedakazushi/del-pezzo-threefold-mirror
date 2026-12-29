"""Finite discriminants, Kodaira--Spencer numerator, and selected fibres."""
import sympy as sp

x, y, w = sp.symbols("x y w")

# Equations on the dense torus, multiplied by x*y.
polynomials = {
    5: y**2 + x*y**2 + x**2*y + x**2 + 2*x + 1 + 2*y,
    6: 1 + x + y + x**2*y + x*y**2 + x**2*y**2,
    7: x**2*y + x + 1 + y + y**2*x,
    8: x**2*y + x + y + x*y**2,
}
finite = {
    5: (w - 3)**5 * (w**2 + 5*w - 25),
    6: (w - 3)**2 * (w - 2)**3 * (w + 6),
    7: (w - 1)**2 * (w**3 - w**2 - 18*w + 43),
    8: w**2 * (w - 4) * (w + 4),
}
fibres = {
    (5, 3): (1 + x) * (1 + y) * (1 + x + y),
    (6, 2): (1 + x) * (1 + y) * (1 + x*y),
    (6, 3): (1 + x + x*y) * (1 + y + x*y),
    (7, 1): (x + y + 1) * (x*y + 1),
    (8, 0): (x + y) * (1 + x*y),
}


def invariants(g):
    qa, qb, qc = sp.Poly(g + w*x*y, y).all_coeffs()
    q = sp.Poly(qb**2 - 4*qa*qc, x)
    assert q.degree() <= 4
    a, b, c, d, e = [q.nth(i) for i in reversed(range(5))]
    i = 12*a*e - 3*b*d + c**2
    j = 72*a*c*e + 9*b*c*d - 27*a*d**2 - 27*b**2*e - 2*c**3
    delta = sp.Poly(sp.expand((4*i**3 - j**2) / 27), w)
    numerator = sp.Poly(2*i*j.diff(w) - 3*j*i.diff(w), w)
    return sp.Poly(i, w), sp.Poly(j, w), delta, numerator


def check_nodes():
    smooth = {}
    # Recover the reduced two-point intersection over Q in each I_2.
    for d, lam, delta, leading in [(6, 3, -3, sp.Rational(1, 81)),
                                   (7, 1, 5, -sp.Rational(1, 625)),
                                   (8, 0, 4, -sp.Rational(1, 256))]:
        eq = sp.Poly(polynomials[d] + lam*x*y, x, y, domain=sp.QQ)
        scale, factors = eq.factor_list()
        assert scale == 1 and len(factors) == 2
        assert all(power == 1 for f, power in factors)
        f, g = (f.as_expr() for f, power in factors)
        basis = sp.groebner([f, g], y, x, order="lex", domain=sp.QQ)
        assert len(basis) == 2 and sp.diff(basis[0], y) == 1
        minimal = sp.Poly(basis[1], x, domain=sp.QQ)
        assert minimal.degree() == 2 and minimal.discriminant() == delta
        jac = sp.diff(f, x)*sp.diff(g, y) - sp.diff(f, y)*sp.diff(g, x)
        norm = sp.resultant(minimal.as_expr(),
                            basis.reduce(sp.expand(x*y*jac))[1], x)
        assert norm != 0
        assert minimal.is_irreducible == (d != 8)
        i, _, disc, _ = invariants(polynomials[d])
        term = disc.exquo(sp.Poly((w - lam)**2, w)).eval(lam)
        assert term == 256 * i.eval(lam)**3 * leading
        # Compute both node-smoothing coefficients independently of j.
        # Use (x-r)/(x-r') on each component, marked at x=infinity.
        P, Q = [sp.solve(factor, y)[0] for factor in (f, g)]
        kappa = sp.cancel(-eq.as_expr() / (x*y*(y-P)*(y-Q)))
        a = sp.cancel(-kappa.subs(y, P) * delta * (P.diff(x)-Q.diff(x))**2)
        num, den = sp.fraction(a)
        numerator = sp.resultant(minimal.as_expr(), num, x)
        denominator = sp.resultant(minimal.as_expr(), den, x)
        assert denominator != 0
        product = numerator / denominator
        assert product * leading == 1
        smooth[d] = sp.rem(num * sp.invert(den, minimal.as_expr(), x),
                           minimal.as_expr(), x)
        print("I2: d =", d, "incidence =", list(basis), "disc =", delta,
              "smoothing product =", product, "leading 1/j =", leading)

    # Split diagrams of the two double fibres over Q(sqrt(-3)).
    assert smooth[6] == -9*x and smooth[8] == -16*x
    b = (-1 + sp.sqrt(-3))/2
    c_p = b * smooth[8].subs(x, 1)/smooth[6].subs(x, b)
    c_q = smooth[8].subs(x, -1)/(b * smooth[6].subs(x, 1/b))
    assert sp.simplify(c_p) == sp.Rational(16, 9)
    assert sp.simplify(c_q) == -sp.Rational(16, 9)
    print("Split h=2: opposite changes of parameter at the two nodes verified.")


def main():
    check_nodes()
    for (degree, parameter), factors in fibres.items():
        assert sp.expand(polynomials[degree] + parameter*x*y - factors) == 0
    for degree, polynomial in polynomials.items():
        i, j, delta, numerator = invariants(polynomial)
        assert delta.monic() == sp.Poly(finite[degree], w, domain=sp.QQ)
        assert delta.degree() + degree == 12
        assert sp.gcd(i, delta).degree() == 0
        assert sp.gcd(i, j).degree() == 0
        # Order n-1 of the numerator at a multiplicative I_n fibre.
        smooth_part = numerator.exquo(sp.gcd(delta, delta.diff()))
        expected = 7*w - 17 if degree == 7 else 1
        assert smooth_part.monic() == sp.Poly(expected, w, domain=sp.QQ).monic()
        assert sp.gcd(smooth_part, delta).degree() == 0
        print("d =", degree, " Delta =", sp.factor(delta.as_expr()),
              " KS numerator =", sp.factor(numerator.as_expr()))


if __name__ == "__main__":
    main()
