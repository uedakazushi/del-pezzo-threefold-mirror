"""Independent checks of the five normal rays and the two conic equations.

This checks the Pfaffian expressions, weights, mutations, and all allocations
in the stated coordinates. It does not verify analytic disk counts or HMS.
"""
from collections import Counter, defaultdict
from itertools import product
from math import comb, gcd

import sympy as sp

from ktheory import boundary
from periods import WEIGHTS, torus
from realization import multiply, mutation, S


def dihedral(h):
    return min(a[i:]+a[:i] for a in (h, h[::-1]) for i in range(len(h)))


def heights(d, n):
    """Insert all adjacent sums, including the closing pair."""
    layer = {(1,)*d}
    while len(next(iter(layer))) < n:
        layer = {h[:i]+(h[i-1]+h[i],)+h[i:]
                 for h in layer for i in range(len(h))}
        # Retain every cyclic choice of the first column and both orientations.
        layer = {t[i:]+t[:i] for h in layer for t in (h, h[::-1])
                 for i in range(len(h))}
    return layer


def pentagons(d):
    for a, b, c, f, e in sorted(heights(d, 5)):
        p, q = a+f-e, c+e-f
        if min(p, q) <= 0:
            continue
        for k in range(1, (b+e-1)//a+1):
            nu = b+e-k*a
            lengths = nu, a+c, nu+k*p+(k-1)*q, q, p
            angles = a, b, c, f, e
            assert all(gcd(h, angles[i-1]) == 1 for i, h in enumerate(angles))
            if any(r % h for r, h in zip(lengths, angles)):
                continue
            assert sum(r//h for r, h in zip(lengths, angles)) == 12-d
            if k == 1 and (a, c) > (f, b):
                continue
            yield a, c, b, e, f, p, q, k, nu


def check_matrix():
    a, h, b, u, v, c1, c2, D, R, w = sp.symbols('a h b u v c1 c2 D R w')
    entries = {(0, 1): R, (0, 2): D, (0, 3): v, (0, 4): u,
               (1, 2): b, (1, 3): h, (1, 4): c2, (2, 3): c1, (2, 4): a,
               (3, 4): w}

    def pf(i, j, k, l):
        return (entries[i, j]*entries[k, l]-entries[i, k]*entries[j, l]
                + entries[i, l]*entries[j, k])
    polys = [pf(*(j for j in range(5) if j != i)) for i in range(5)]
    assert polys == [b*w-a*h+c1*c2, D*w-a*v+c1*u, R*w-c2*v+h*u,
                     a*R-c2*D+b*u, R*c1-D*h+v*b]
    for idx, pivot in [((1, 3, 4), D), ((0, 1, 2), w)]:
        # After inverting a pivot the three displayed equations imply all five.
        reduced = sp.groebner([sp.Symbol('r')*pivot-1]+[polys[i] for i in idx],
                              sp.Symbol('r'), a, h, b, u, v, c1, c2, D, R, w)
        assert all(not reduced.reduce(g)[1] for g in polys)
    return polys, (a, h, b, u, v, c1, c2, D, R, w)


def check_weights(row, d, matrix):
    a, c, b, e, f, p, q, k, nu = row
    m, n = a+c, b+e
    weights = a, c, b, e, f, p, q, n-q, nu+(k-1)*a, m-b
    assert min(weights) >= 0
    polys, variables = matrix
    for g, degree in zip(polys, (m, a+f, c+e, b+e, b+f)):
        for exps in sp.Poly(g, *variables).monoms():
            assert sum(j*t for j, t in zip(exps, weights)) == degree
    if d == 5:
        assert set(weights) == {1}
        return
    assert (m == b) != (n == q)
    # The canonical weight of the complete intersection after eliminating
    # one variable is -2. Check both its degrees and the other elimination.
    L, R = (a, f), ((b, e) if n == q else (c, e))
    if d == 4:
        assert L == R == (1, 1)
    else:
        deg = sum(WEIGHTS[d])
        assert any(sum(h) == deg and sum(j) in h and
                   sorted((deg-sum(j), *j)) == list(WEIGHTS[d])
                   for h, j in ((L, R), (R, L)))


def disks(i, j, ell, k, pole=(0, 0)):
    result = Counter()
    # A chosen C2-root contributes k-1 freely allocatable zeros.
    for x, y in product(range(i+1), range(j+1)):
        n = ell+k*x+(k-1)*y
        for r in range(n+1):
            result[x+y+pole[0], r+pole[1]] += comb(i, x)*comb(j, y)*comb(n, r)
    return result


def check_polygon(row, d):
    a, c, b, e, f, p, q, k, nu = row
    # Start with the intermediate expression after k inverse mutations.
    mid = {(i-a, j-b): comb(q, i)*comb(q-i, j)
           for i in range(q+1) for j in range(q-i+1)}
    mid = multiply(mid, {(i, 0): comb(p, i) for i in range(p+1)})
    lam = b+e-q
    mid = multiply(mid, {(0, i): comb(lam, i) for i in range(lam+1)})
    expr = mid
    for _ in range(k):
        expr = mutation(expr, S)
    if d == 5:
        assert {(-x, y): t for (x, y), t in expr.items()} == torus(d, 1)
    else:
        def swap(g):
            return {(y, x): t for (x, y), t in g.items()}

        rect = swap(mutation(swap(mid), S))
        if lam:
            rect = mutation({(x, -y): t for (x, y), t in rect.items()}, S)
        u, v = (b, e) if lam == 0 else (e, c)
        assert rect == {(i-a, j-u): comb(a+f, i)*comb(u+v, j)
                        for i in range(a+f+1) for j in range(u+v+1)}
    rays = boundary(expr)
    right = nu+k*p+(k-1)*q
    assert rays == {(1, 0): (nu//a, a), (0, 1): ((a+c)//b, b),
                    (-1, 0): (right//c, c), (k-1, -1): (q//f, f),
                    (k, -1): (p//e, e)}
    seen = set()
    for i, j, ell in product(range(p+1), range(q+1), range(nu+1)):
        upper = disks(i, j, ell, k)
        lower = disks(p-i, q-j, nu-ell, k, (-a, -b))
        assert multiply(upper, lower) == expr
        seen.add(tuple(sorted(upper.items())))
    assert len(seen) == (p+1)*(q+1)*(nu+1)
    return len(seen)


def check():
    counts = [len({dihedral(h) for d in range(1, n+1)
                   for h in heights(d, n)}) for n in range(1, 6)]
    assert counts == [1, 2, 3, 7, 15]
    matrix = check_matrix()
    table = [("14523 25713 34721 35812", "17235 17423 18325 25134 27314 28513"),
             ("13412 23511", "14123 15213 15312"),
             ("12311", "13112 13211"), ("11211", ""), ("", "11111")]
    for d in range(1, 6):
        rows = list(pentagons(d))
        entries = defaultdict(set)
        count = 0
        for row in rows:
            a, c, b, e, f, *_ = row
            entries[int(a+c != b)].add(''.join(str(x) for x in (a, c, b, e, f)))
            check_weights(row, d, matrix)
            count += check_polygon(row, d)
        assert tuple(' '.join(sorted(entries[i])) for i in (0, 1)) == table[d-1]
        assert len(rows) == (28, 12, 5, 2, 1)[d-1]
        assert count == (2402, 437, 88, 20, 8)[d-1]
        print('Degree', d, 'pentagons', len(rows), 'ordered expressions', count)


def check_orbits():
    """Check degree h=1, allowing changes of winding independently of the proof."""
    from realization import normal3
    counts = [(28, 294, 994, 1086, 2402, 1203, 1203),
              (12, 85, 195, 145, 437, 220, 220),
              (5, 25, 39, 19, 88, 44, 44),
              (2, 7, 8, 3, 20, 10, 9),
              (1, 3, 3, 1, 6, 3, 3)]
    for d, answer in enumerate(counts, 1):
        ordered, unordered, sums = set(), set(), set()
        hpoly = Counter()
        for a, c, b, e, f, p, q, k, nu in pentagons(d):
            hpoly.update({0: 1, 1: p+q+nu, 2: p*q+(p+q)*nu, 3: p*q*nu})
            for i, j, ell in product(range(p+1), range(q+1), range(nu+1)):
                upper = disks(i, j, ell, k)
                lower = disks(p-i, q-j, nu-ell, k, (-a, -b))
                poly = {(x, y, 1): v for (x, y), v in upper.items()}
                poly.update({(x, y, -1): v for (x, y), v in lower.items()})
                key = normal3(poly, True)
                flip = normal3({(x, y, -z): v for (x, y, z), v in poly.items()}, True)
                ordered.add(key)
                unordered.add(min(key, flip))
                sums.add(normal3(poly))
        result = tuple(hpoly[t] for t in range(4)) + (
            len(ordered), len(unordered), len(sums))
        print('Degree', d, 'pentagons, coefficients and orbit counts:', result)
        assert result == answer


if __name__ == '__main__':
    check()
    check_orbits()
