"""Check the character lattices and symmetries in the cover classification."""
from math import gcd

from sympy import Poly, expand, QQ

from pencils import polynomials, invariants, w, fibres


def invariants_of_sign(h, e):
    # Powers of z,v fixed by all r_c a^alpha.  First use r_{mu_h}.
    # On the Laurent torus, convenient basis vectors are
    # tau=(zv)^2 and l=z^h/(zv)^e.  The following test uses the two
    # original generators, not the proposed basis.
    def invariant(i, j):
        return (i-j) % h == 0 and (e*(i-j)+h*j) % (2*h) == 0

    tau, ell = (2, 2), (h-e, -e)
    assert invariant(*tau) and invariant(*ell)
    assert abs(tau[0]*ell[1]-tau[1]*ell[0]) == 2*h
    lattice = [(i, j) for i in range(2*h) for j in range(2*h)
               if invariant(i, j)]
    assert len(lattice) == 2*h
    assert all(invariants_exponents(i, j, h, e) == (i, j)
               for i, j in lattice)
    # Both coordinate vectors (2h,0), (0,2h) belong to the lattice.
    scale = [2*h, 2*h]
    for exp in lattice:
        for k in range(2):
            scale[k] = gcd(scale[k], exp[k])
    vals = [(2//s, t//s) for t, s in zip(ell, scale)]
    (a, b), (c, d) = vals
    index = abs(a*d-b*c)
    if e == 0 and h % 2 == 0:
        assert vals == [(1, h//2), (1, 0)] and index == h//2
    elif h % 2 == 1:
        assert sorted([a, c]) == [1, 2] and index == h
        if e == 0:
            assert vals == [(2, h), (1, 0)]
    else:
        assert vals == [(2, h-1), (2, -1)] and index == 2*h
        assert [a*(h//2-1)-b, c*(h//2-1)-d] == [d, b]
    other_e = (e+h) % 2
    swap = {(j, i) for i, j in lattice}
    alternate = {(i, j) for i in range(2*h) for j in range(2*h)
                 if (i-j) % h == 0 and (other_e*(i-j)+h*j) % (2*h) == 0}
    assert swap == alternate
    return tuple(sorted([a, c])), index


def invariants_exponents(i, j, h, e):
    u = (i-j)//h
    t = (j+e*u)//2
    return (2*t+(h-e)*u, 2*t-e*u)


def check_elliptic():
    expected = {(5, 3): 1, (6, 2): 1, (6, 3): 1, (7, 1): 1, (8, 0): 2}
    for degree, shift in fibres:
        i, _, delta, _ = invariants(polynomials[degree])
        assert 3*i.degree()-delta.degree() == degree
        # Dilation invariance of j(t) at t=w-shift forces the denominator's
        # nonzero exponents to coincide modulo the order.  Check sufficiency.
        den = Poly(delta.as_expr().subs(w, w+shift), w, domain=QQ)
        num = Poly(i.as_expr().subs(w, w+shift)**3, w, domain=QQ)
        exponents = [term[0] for term in den.monoms()]
        order = 0
        for power in exponents:
            order = gcd(order, power-min(exponents))
        assert order == expected[degree, shift]
        if order == 2:
            assert expand((num.as_expr().subs(w, -w)*den.as_expr()
                           - num.as_expr()*den.as_expr().subs(w, -w))) == 0
        print("d =", degree, "lambda =", shift,
              "pole at zero =", min(exponents), "scaling order =", order)


if __name__ == "__main__":
    seen = {}
    for h in range(1, 65):
        for e in [0, 1]:
            key = invariants_of_sign(h, e)
            if h % 2 or e:
                assert seen.setdefault(key, h) == h
    print("All 128 sign characters checked for h up to 64.")
    check_elliptic()
