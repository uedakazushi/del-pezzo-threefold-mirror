"""Check the weight comparisons and the stabilizer in the two LG charts."""
from itertools import product
from math import gcd, prod


def powers(order):
    """Window of weights on the zero fibre, in the order of the flags."""
    return range(0, -order, -1)


def contributions(twist):
    """Invariant monomials in Hom on the smooth chart for one centre.

    The two entries are powers of v for the unit and normal summands.
    """
    return tuple(j for j in (-twist, -twist-1) if j >= 0)


def window(order):
    for r, s in product(powers(order), repeat=2):
        difference = s-r
        assert len(contributions(difference)) == (2 if r > s else int(r == s))
        for k in (1, 2, 7):
            assert not contributions(difference + order*k)
            assert len(contributions(difference - order*k)) == 2
    # A longer list encounters the zero-weight term in both directions.
    assert len(contributions(-order + order)) == 1
    assert len(contributions(order - order)) == 1


def stabilizer(exponents, ell):
    """Enumerate K_1 via m-th roots, using angles with denominator m^2."""
    m = max(exponents)
    den = m*m
    b = tuple(m//p for p in exponents)
    assert sum(b) == m and all(m % p == 0 for p in exponents)
    lifts = list(product(*(range(p) for p in exponents)))
    group = set()
    for a in lifts:
        phase = -sum(i*w for i, w in zip(a, b)) % m
        g = m*phase
        alpha = tuple((ell*phase*w + i*w*m) % den for i, w in zip(a, b))
        eta = ell*g % den
        assert all(p*x % den == eta for p, x in zip(exponents, alpha))
        assert (g+sum(alpha)) % den == eta
        group.add(alpha + (g,))
    assert len(group) == prod(exponents)
    assert {p[-1] for p in group} == set(range(0, den, m))
    assert len({ell*p[-1] % den for p in group}) == m//gcd(m, ell)
    # The grading torus rescales the fibre variable with weight -m.
    assert ell*m - (sum(b)*ell + m) == -m


if __name__ == "__main__":
    for ell in range(1, 97):
        window(ell)
        for exponents in ((6, 3, 2), (4, 4, 2), (3, 3, 3)):
            stabilizer(exponents, ell)
    print("Windows 1..96, three systems of weights and K_1 actions checked.")
