"""Tests for factorizations.tex, §§2–5 and 11.  Run with Python 3 and SymPy."""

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



def lines_and_roots(d):
    """Solve the integral equations, with no Weyl-orbit assumptions."""
    from collections import Counter
    from math import isqrt

    def tuples(n, target, norm):
        if not n:
            if target == norm == 0:
                yield ()
            return
        if n*norm < target*target:
            return
        bound = isqrt(norm)
        for b in range(-bound, bound+1):
            for tail in tuples(n-1, target-b, norm-b*b):
                yield (b,) + tail

    r = 9-d
    # (3t - a)^2 <= r (t^2 + b), for (-K).C = a and C^2 = -b.
    def solve(a, b):
        m = (3*a+isqrt(r*(a*a+d*b)))//d
        return {(t,) + tail for t in range(-m, m+1)
                for tail in tuples(r, 3*t-a, t*t+b)}

    lines, roots = solve(1, 1), solve(0, 2)
    assert len(lines) == [0, 240, 56, 27, 16, 10, 6, 3][d]
    disjoint = [(e, f) for e in lines for f in lines
                if e[0]*f[0] == sum(i*j for i, j in zip(e[1:], f[1:]))]
    pairs = Counter(tuple(i-j for i, j in zip(e, f)) for e, f in disjoint)
    assert set(pairs) == roots
    # Test the possible collisions after the simultaneous resolution:
    # the nonnegative representatives coincide only for the two opposite roots.
    def form(x, y):
        return x[0]*y[0] - sum(i*j for i, j in zip(x[1:], y[1:]))

    def positive(x, a):
        b = min(form(x, a), 0)
        return tuple(i+b*j for i, j in zip(x, a))

    for a in roots:
        reps = {e: positive(e, a) for e in lines}
        assert set(reps.values()) == {e for e in lines if form(e, a) >= 0}
        matches = [(e, f) for e, f in disjoint if reps[e] == reps[f]]
        assert len(matches) == 2*pairs[a]
        for e, f in matches:
            sign = -form(e, a)
            assert abs(sign) == 1
            assert tuple(i-j for i, j in zip(e, f)) == tuple(sign*j for j in a)
    assert len(set(pairs.values())) == (2 if d == 6 else 1)
    return roots, pairs


def polygon_check(d, rho, length):
    """Build the finite root set by reflections. Sum signed areas independently."""
    from fibres import intersections
    from collections import Counter

    Q, _ = intersections(d, rho)
    n = Q.rows
    delta, = Q.nullspace()
    mult = list(map(int, delta/min(delta)))
    j = mult.index(1)
    B = -Q.minor_submatrix(j, j)
    simple = [tuple(map(int, col)) for col in sp.eye(n-1).columnspace()]
    rem = mult[:j]+mult[j+1:]
    lifts = simple[:j]+[tuple(-m for m in rem)]+simple[j:]
    factors = [(a, (int(i == j), c)) for i, a in enumerate(lifts)
               for _ in range(mult[i]) for c in (0, 1)]
    assert len(factors) == length
    duals = {a: tuple(map(int, B*sp.Matrix(a))) for a in lifts}

    def step(x, a):
        m = sum(i*j for i, j in zip(x, duals[a]))
        return tuple(i-m*j for i, j in zip(x, a)), -m

    roots = set(simple)
    pending = list(simple)
    while pending:
        x = pending.pop()
        for a in simple:
            v, _ = step(x, a)
            if v not in roots:
                pending.append(v)
                roots.add(v)
    assert 2*len(roots) == (n-1)*length
    Z = sp.Matrix(list(roots))
    assert Z.T*Z*B == length*sp.eye(n-1)
    for h in [1, 2, 3]:
        twice = 0
        for root in roots:
            x = root
            u = v = 0
            for a, (r, s) in factors*h:
                x, m = step(x, a)
                twice -= m*(u*s-v*r)
                u, v = u+m*r, v+m*s
            assert x == root and u == v == 0
        assert twice == 2*h*length
        if n == 2:
            parities = Counter((u % 2, v % 2) for a, (u, v) in factors*h)
            assert set(parities.values()) == {h} and len(parities) == 4
    return len(roots)


def geometric_check():
    from numerics import table
    from collections import Counter

    count = Counter()
    for d, rho, _a, _k, _r, N in table():
        count[d] += polygon_check(d, rho, N)
    for d in range(1, 8):
        roots, pairs = lines_and_roots(d)
        assert count[d] == len(roots)
        print(f"d={d}: {len(roots)} roots, multiplicities {dict(Counter(pairs.values()))}")
    assert count[8] == 2
    print("All nine root systems: reflection polygons, areas and rank-one parities OK")


def main():
    geometric_check()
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
