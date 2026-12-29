"""Tests for factorizations.tex, §§2–3.  Run with Python 3 and SymPy."""

from random import Random
from fractions import Fraction

import sympy as sp


v, q = sp.symbols("v q")


def twist(a):
    # v = u*q**i is the tangent character at the first endpoint.
    column = sp.Matrix([1 / (1 - 1/v), v**(-a) / (1 - v)])
    row = sp.Matrix([[1 - q/v, v**a * (1 - q*v)]])
    return (sp.eye(2) - column * row).applyfunc(sp.cancel)


def check_block(a):
    m = twist(a)
    assert sp.cancel(m.det() + q) == 0
    swap = sp.Matrix([[0, v**(a+1)], [v**(-1-a), 0]])
    assert (m.subs(q, 1) - swap).applyfunc(sp.cancel).is_zero_matrix
    pair = m * twist(a+1) - sp.diag(q/v, q*v)
    assert pair.applyfunc(sp.cancel).is_zero_matrix
    for r, s, fixed, slope in [(0, 1, v/(v-1), a+1), (1, 0, -1/(v-1), -a-1)]:
        entry = m[r, s]
        assert sp.cancel((entry.diff(q) / entry).subs(q, 1) - fixed) == 0
        assert sp.cancel((v * entry.diff(v) / entry).subs(q, 1) - slope) == 0


def path(n, word, j, u):
    # Trace the surviving term in column j on the infinite chain.
    pos, power, deriv = j, 0, Fraction(0)
    for i, a in reversed(word):
        if (pos - i) % n == 0:
            deriv -= pos * (a+1) + Fraction(1, u-1)
            pos += 1
            power -= a+1
        elif (pos - i - 1) % n == 0:
            deriv += (pos-1) * (a+1) + Fraction(u, u-1)
            pos -= 1
            power += a+1
    return pos, power, deriv


def rhs(n, word):
    # Back substitution for the Euler matrix of the cycle, including I_2.
    def e(i, j):
        return int((i-j) % n == 0)

    def chi(i, j):
        return 2*e(i, j) - e(i, j+1) - e(i+1, j)

    t = [1] * len(word)
    for r in reversed(range(len(t))):
        t[r] -= sum(chi(word[r][0], word[s][0]) * t[s] for s in range(r+1, len(t)))
    return len(t) - sum((a+1)*c for (_, a), c in zip(word, t))


def check_word(n, word, coeff=None):
    expected = rhs(n, word)
    for u in (3, -4):
        total = 0
        for j in range(-1, n-1):
            pos, power, deriv = path(n, word, j, u)
            shifted = path(n, word, j+n, u)
            assert shifted == (pos+n, power, deriv+n*power)
            total += deriv-j*power
            if coeff is not None:
                assert pos == j
                assert power == coeff[(j-1) % n] - coeff[j]
                assert deriv-j*power == coeff[j]
        assert total == expected
    if coeff is not None:
        assert expected == sum(coeff)


def main():
    for a in range(-4, 5):
        check_block(a)
    rand = Random(1021)
    for n in range(2, 10):
        def make():
            return rand.randrange(n), rand.randrange(-5, 6)
        for length in range(33):
            check_word(n, [make() for _ in range(length)])
            coeff, word = [0]*n, []
            for _ in range(length // 2):
                i, a = make()
                coeff[i] += 1
                word.extend([(i, a), (i, a+1)])
            check_word(n, word, coeff)
    print("I_2 to I_9: twist blocks, deck translation, trace and Cartier pairs OK")


if __name__ == "__main__":
    main()
