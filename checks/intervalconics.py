"""Two intervals: verify the two smoothings, disk exponents and mutations.

All equations are checked over polynomial or rational function rings.
The existence and signs of the disks are arguments in the paper.
"""
from collections import Counter
from itertools import combinations, product
from math import comb

import sympy as sp

from periods import moments, torus
from realization import interval_models, multiply


def pf4(mat):
    return mat[0, 1]*mat[2, 3]-mat[0, 2]*mat[1, 3]+mat[0, 3]*mat[1, 2]


def check_quadrics():
    x, v, y, w, u, r, t, b, sigma = sp.symbols('x v y w u r t b sigma')
    f, g, a = sp.symbols('f g a')
    D = sp.Matrix([[x, y], [v, w]])
    A = sp.Matrix([[f, g], [g, a]])
    Q = sp.Matrix([[u, r], [r, t]])
    Z = D.adjugate().T*Q-sigma*A*D
    eqs = [D.det()-sigma*b, *Z, *(b*Q-D.T*A*D), Q.det()-sigma**2*A.det()]

    # On v != 0 the first equation, the first row of Z and b*u=A(x,v)
    # eliminate y, r, t, a. Verify that every other equation follows.
    subs = {y: (x*w-sigma*b)/v, a: (b*u-f*x**2-2*g*x*v)/v**2,
            r: (w*u-sigma*(f*x+g*v))/v}
    subs[t] = ((w*r-sigma*(f*y+g*w))/v).subs(subs)
    assert all(sp.cancel(e.subs(subs)) == 0 for e in eqs)

    def skew(entries):
        M = sp.zeros(4)
        for (i, j), value in zip(combinations(range(4), 2), entries):
            M[i, j] = value
        return M-M.T

    K = skew([-t, -sigma*f, r-sigma*g, -r-sigma*g, -sigma*a, -u])
    adj = skew([K[2, 3], -K[1, 3], K[1, 2], K[0, 3], -K[0, 2], K[0, 1]])
    R = sp.Matrix([x, v, y, w])
    assert (K*R-sp.Matrix([Z[0, 1], Z[1, 1], -Z[0, 0], -Z[1, 0]])).expand().is_zero_matrix
    assert sp.expand(pf4(K)-eqs[-1]) == 0
    big = sp.Matrix.vstack(sp.Matrix.hstack(sp.zeros(1), R.T),
                           sp.Matrix.hstack(-R, adj))
    pf = [pf4(big.minor_submatrix(i, i)) for i in range(5)]
    assert {sp.expand(s*e) for e in pf for s in (-1, 1)} == {
        sp.expand(s*e) for e in [*Z, eqs[-1]] for s in (-1, 1)}
    assert sp.Matrix([big[i, j] for i, j in combinations(range(5), 2)]).jacobian(
        [x, v, y, w, u, r, t, f, g, a]).det() != 0

    # At beta=1 the nine equations span exactly the nine Segre minors.
    flag = sp.Matrix([[b, x, y], [v, u, r-sigma/2], [w, r+sigma/2, t]])
    q1 = [e.subs({f: 0, g: sp.Rational(1, 2), a: 0}) for e in eqs]
    q2 = [flag.minor(i, j) for i, j in product(range(3), repeat=2)]
    coords = (b, x, v, y, w, u, r, t, sigma)
    terms = [sp.Poly(e, *coords).as_dict() for e in q1+q2]
    keys = set().union(*terms)
    mat = sp.Matrix([[e.get(k, 0) for k in sorted(keys)] for e in terms])
    assert mat[:len(q1), :].rank() == mat[len(q1):, :].rank() == mat.rank() == 9
    print('Two columns: affine elimination, five Pfaffians and nine Segre minors.')


def check_cubic():
    # W1+W2+W3=0. Work on p1 != 0 with delta=sigma*c.
    p, q, delta, r, b, u, v, w = sp.symbols('p q delta r b u v w')
    P = (p, q, -p-q)
    E = (0, delta/p, -delta/p)
    Q = tuple(r*t+b*e for t, e in zip(P, E))
    W = tuple(zip(P, Q))
    inds = list(product((0, 1), repeat=3))
    T = {}
    for i, j, k in inds:
        value = W[0][i]*W[1][j]*W[2][k]
        constant = P[0]*P[1]*P[2]*r**(i+j+k)
        T[i, j, k] = sp.cancel((value-constant)/b + u*r**(i+j+k))
        assert b not in sp.denom(T[i, j, k]).free_symbols

    # After removing b*u=p1*p2*p3 each equation is identically zero.
    def zero(expr):
        return sp.cancel(expr.subs(u, P[0]*P[1]*P[2]/b)) == 0

    def cyclic(i, j, k, pos):
        key = i, j, k
        return key[-pos:]+key[:-pos]

    minors = []
    for m in range(3):
        for i in range(2):
            diff = T[cyclic(i, 0, 1, m)]-T[cyclic(i, 1, 0, m)]
            assert sp.cancel(diff-delta*W[m][i]) == 0
        for j, k in product(range(2), repeat=2):
            assert zero(P[m]*T[cyclic(1, j, k, m)]-Q[m]*T[cyclic(0, j, k, m)])
        A = sp.Matrix([[T[cyclic(i, j, k, m)] for j, k in product(range(2), repeat=2)]
                       for i in range(2)])
        minors.extend(A[:, cols].det() for cols in combinations(range(4), 2))
    assert all(zero(a) for a in minors)
    assert all(sp.cancel(T[key].subs(delta, 0)-r**sum(key)*u) == 0 for key in inds)

    # The ten relations specifying the eight tensor entries have two dependencies.
    tensor = dict(zip(inds, sp.symbols('z0:8')))
    basis = [tensor[key] for key in inds if key[0] <= key[1] <= key[2]]
    basis += [tensor[cyclic(i, 0, 1, m)]-tensor[cyclic(i, 1, 0, m)]
              for i, m in product(range(2), range(3))]
    assert sp.Matrix(basis).jacobian(list(tensor.values())).rank() == 8
    # On Segre itself contraction in two slots gives the scaled W_i.
    vec = [(p, q), (r, u), (v, w)]
    pure = {(i, j, k): vec[0][i]*vec[1][j]*vec[2][k] for i, j, k in inds}
    rows = [[pure[cyclic(i, 0, 1, m)]-pure[cyclic(i, 1, 0, m)] for i in range(2)]
            for m in range(3)]
    det = sp.Matrix(rows[:2]).det()
    assert all(sp.expand(det*pure[i, j, k]-rows[0][i]*rows[1][j]*rows[2][k]) == 0
               for i, j, k in inds)
    print('Two columns: cubic transition, tensor contractions and 18 minors.')


def strip(i, j, l=0, m=0, sign=1):
    """Exponents in coordinates s=v/u, t after removal of u or 1/u."""
    f = {(0, l+h): comb(i, h) for h in range(i+1)}
    f.update({(sign, m+h): comb(j, h) for h in range(j+1)})
    return f


def powers(s, t, f):
    return sum(a*s**i*t**j for (i, j), a in f.items())


def check_intervals():
    s, t = sp.symbols('s t')
    G = 1+t
    types = Counter()
    seen = set()
    for d, l, R, m, N in interval_models():
        rho = 2 if d == 7 else 1
        if d == 6:
            rho = 2 if (R, N) in ((0, 2), (1, 1)) else 3
        ref = torus(d, rho)
        std = powers(s, t, ref)
        for i, j in product(range(R+1), range(N+1)):
            a, b = strip(i, j), strip(R-i, N-j, l, m, -1)
            pair = multiply(a, b)
            assert moments(pair, 5) == moments(ref, 5)
            types[d, rho] += 1
            if l == m:
                D = N-R
                if 2*(j-i) < D:
                    # Exchange the two sides and invert s.
                    assert strip(R-i, N-j) == {(-x, y-l): n for (x, y), n in b.items()}
                    assert strip(i, j, l, m, -1) == {(-x, y+l): n for (x, y), n in a.items()}
                    continue
                k = j-i
                n = N-max(D, k)
                # Root of C1, then root of C2: (free if a=0, free if a'=0).
                root1 = strip(0, k)
                root2 = strip(max(D-k, 0), max(k-D, 0))
                assert multiply(root1, {(0, h): comb(i, h) for h in range(i+1)}) == a
                assert multiply(root2, {(-1, h+l): comb(n-i, h)
                                        for h in range(n-i+1)}) == b
                if (d, D, k) in seen and d != 6:
                    continue
                seen.add((d, D, k))
                expr = powers(s, t, pair)
                if D == 0:
                    assert (N, -l) == {2: (4, 2), 3: (3, 2), 4: (2, 1)}[d]
                    assert sp.cancel(expr-(1+s*G**k)**2*G**(N-k)*t**l/s) == 0
                    if d == 3:
                        model = (1+s*G**k)**2*G**(3-k)/(s*t)
                        adjusted = model.subs({s: s*t**k, t: 1/t}, simultaneous=True)
                        assert sp.cancel(expr-adjusted) == 0
                elif D == 1:
                    assert sp.cancel(expr-(1+s*G**k)*(1+s*G**(k-1))*G**(N-k)*t**l/s) == 0
                    if d == 5:
                        assert sp.cancel(expr.subs(s, 1/(s*G**(k-1)))-std) == 0
                elif D == 2:
                    g = sp.cancel(expr.subs(s, s/G**(k-1))).subs(t, t*(1+s))
                    if d == 5:
                        g = g.subs(s, s/t)
                    assert sp.cancel(g-std) == 0
                else:
                    assert D == 3 and (d, rho) == (6, 3)
                    g = sp.cancel(expr.subs(s, s/G**(k-2))).subs(t, t*(1+s))
                    g = sp.cancel(g.subs(s, s/t)).subs(t, t*(1+s))
                    assert sp.cancel(g-std) == 0
            else:
                if i > R-i or (i == R-i and j > N-j):
                    continue
                expr = powers(s, t, pair)
                if d in (7, 8):
                    assert sp.cancel(expr.subs(s, s*t)-std) == 0
                elif rho == 2:
                    if not j:
                        assert sp.cancel(expr.subs(s, 1/s)-std) == 0
                    else:
                        A = 1+1/t*(1+1/s)
                        B = s*(1+t*(1+1/s))
                        assert sp.cancel(s*t*A-powers(s, t, a)) == 0
                        assert sp.cancel(B/(s*t)-powers(s, t, b)) == 0
                else:
                    assert (d, rho) == (6, 3)
                    if not i:
                        count = (1+s*G**2)*(s+1/t)/s
                        assert sp.cancel(count.subs(s, s/t)-expr) == 0
                        expr = sp.cancel(expr.subs(s, s/G))
                    assert sp.cancel(expr.subs(t, s*t)-std) == 0
    assert sum(types.values()) == 93
    print('Two interval models: 93 disk assignments, by type:', sorted(types.items()))


if __name__ == '__main__':
    check_quadrics()
    check_cubic()
    check_intervals()
