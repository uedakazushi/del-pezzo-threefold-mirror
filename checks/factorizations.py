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


def mixed_invariants():
    # In degree six, even after forgetting the marking of the annulus or disk,
    # the indicated numerical invariants recover the ordered multiplicities.
    ann, disk = {}, {}
    for h in range(1, 65):
        for j in range(h+1):
            a, b = h-j, j
            parts = [(m, n) for m, n in [(a, 2), (b, 3)] if m]
            branch = sum(2*m*n for m, n in parts)
            k, n = len(parts), sum(l for _, l in parts)
            r = n-k+2
            e = 5-r
            assert branch == 4*h+2*j
            assert e == (2 if not b else 1 if not a else 0)
            # The cone of HH(Perf(mF)) -> HH(directed).
            dimensions = [0]*3
            for m, l in parts:
                chi = 2*l*m
                rank = l+1
                dimensions[0] += chi-rank + m
                dimensions[1] += (2*m+l-1)-rank
                dimensions[2] += 3*m+l-3
                assert 2-2*(1+l*(m-1)) == 2*l-chi
            assert dimensions == [branch+h-n-k, 2*h-2*k, 3*h+n-3*k]
            assert branch-n-k >= 0
            ann_key = tuple(sorted(m for m, _ in parts)), branch+e
            disk_key = tuple(dimensions)
            assert ann_key not in ann and disk_key not in disk
            ann[ann_key] = disk[disk_key] = (a, b)
    assert disk[(5, 0, 5)] == (1, 1)
    print(f"Degree six: {len(ann)} pairs up to winding 64 separated by both tests")


def main():
    for a in range(-4, 5):
        check_block(a)
    mixed_invariants()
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
