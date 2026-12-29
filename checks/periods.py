"""Check Laurent periods against the Gromov-Witten formulae in CCGK.

Use rational numbers throughout, including the alternating V_5 formula.
The proof for all coefficients is in the paper.  This samples n=0,...,10.
"""
from collections import defaultdict
from fractions import Fraction
from math import comb, factorial as fact, prod

from sympy import Poly

from numerics import table
from pencils import x, y, polynomials

WEIGHTS = {1: (1, 2, 3), 2: (1, 1, 2), 3: (1, 1, 1)}


def torus(d, rho):
    if d <= 3:
        b, c, e = WEIGHTS[d]
        g = (1+x+y)**(b+c+e)
    elif d == 4:
        b = c = 1
        g = (1+x)**2*(1+y)**2
    else:
        b = c = 1
        lam = {(5, 1): 3, (6, 2): 2, (6, 3): 3, (7, 2): 1, (8, 1): 0}
        g = polynomials[d] + lam[d, rho]*x*y
    return {(i-b, j-c): int(a) for (i, j), a in Poly(g, x, y).terms()}


def moments(polynomial, order):
    current = {(0, 0): 1}
    result = [1]
    for n in range(1, order+1):
        out = defaultdict(int)
        for (a, b), c in current.items():
            for (i, j), u in polynomial.items():
                out[a+i, b+j] += c*u
        result.append(out.get((0, 0), 0))
        current = out
    return result


def surface_series(d, n):
    """CCGK G.3, G.5–G.11 before the exponential normalisation."""
    if d <= 3:
        weights = WEIGHTS[d]
        return Fraction(fact(sum(weights)*n),
                        fact(n)*prod(fact(b*n) for b in weights))
    if d == 4:
        return Fraction(fact(2*n)**2, fact(n)**5)
    if d == 5:
        return sum(Fraction(fact(n+j), fact(n-j)**2*fact(j)**3)
                   for j in range(n+1))
    if d == 6:
        return sum(Fraction(1, fact(a)*fact(b)*fact(c)*fact(e)
                            * fact(a+b-e)*fact(c+e-a))
                   for a in range(n+1) for b in range((n-a)//2+1)
                   for c in range((n-a)//2-b+1)
                   if max(a-c, 0) <= (e := n-a-2*b-2*c) <= a+b)
    if d == 7:
        return sum(Fraction(1, fact(i)*fact(j)*fact(i+j-k)*fact(k-i)*fact(k-j))
                   for i in range(n+1) for j in range(n-i+1)
                   if max(i, j) <= (k := n-i-j) <= i+j)
    assert d == 8
    return (sum(Fraction(1, (fact(i)*fact(n//2-i))**2) for i in range(n//2+1))
            if not n % 2 else Fraction(0))


def surface_period(d, moments):
    raw = [surface_series(d, n) for n in range(len(moments))]
    centre = raw[1]
    coefficients = []
    for n in range(len(moments)):
        normal = sum(fact(n)*raw[i]*(-centre)**(n-i)/fact(n-i)
                     for i in range(n+1))
        ct = sum(comb(n, i)*moments[i]*(-moments[1])**(n-i)
                 for i in range(n+1))
        assert normal == ct
        coefficients.append(ct)
    assert coefficients[4] > coefficients[2]**2
    return coefficients


def quantum(d, rho, n):
    """Coefficient of t^(2n) in the regularised quantum period."""
    if d <= 3:
        weights = WEIGHTS[d]
        g = Fraction(fact(sum(weights)*n),
                     fact(n)**2 * prod(fact(b*n) for b in weights))
    elif d == 4:
        g = Fraction(fact(2*n)**2, fact(n)**6)
    elif d == 5:
        h = Fraction(0)
        g = Fraction(0)
        for i in range(n+1):
            if i:
                h += Fraction(1, i)
            g += ((-1)**n * Fraction(fact(n)**3, (fact(i)*fact(n-i))**5)
                  * (1-5*(2*i-n)*h))
        assert g*fact(n)**2 == sum(comb(n, i)**2*comb(n+i, i) for i in range(n+1))
    elif d == 6 and rho == 2:
        g = sum(Fraction(fact(n), (fact(i)*fact(n-i))**3) for i in range(n+1))
    elif d == 6 and rho == 3:
        g = sum(Fraction(1, (fact(i)*fact(j)*fact(n-i-j))**2)
                for i in range(n+1) for j in range(n-i+1))
    elif d == 7:
        g = sum(Fraction(1, fact(i)**3*fact(n-2*i)*fact(n-i))
                for i in range(n//2+1))
    else:
        assert d == 8
        g = Fraction(1, fact(n//2)**4) if not n % 2 else 0
    return g * fact(2*n)


if __name__ == "__main__":
    print("d rho centre variance third_moment fourth_moment coefficients_t2_t4_t6")
    for d, rho, *_ in table():
        m = moments(torus(d, rho), 10)
        coefficients = [comb(2*n, n)*c for n, c in enumerate(m)]
        assert all(c == quantum(d, rho, n) for n, c in enumerate(coefficients))
        v, third, fourth = surface_period(d, m)[2:5]
        assert v > 0 and (third == 0) == (d == 8)
        print(f"{d} {rho:3} {m[1]:6} {v:8} {third:12} {fourth:12} {coefficients[1:4]}")
