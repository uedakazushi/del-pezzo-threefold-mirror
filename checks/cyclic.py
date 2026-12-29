"""Finite checks for papers/cyclic.tex. No Fukaya or HKR equivalence is assumed here."""

from collections import Counter
from fractions import Fraction

from numerics import table

# Multiplicities of irreducible components, in no particular order.
MULT = (
    (1, 2, 2, 3, 3, 4, 4, 5, 6),
    (1, 1, 2, 2, 2, 3, 3, 4),
    (1, 1, 1, 2, 2, 2, 3),
    (1, 1, 1, 1, 2, 2),
    (1,) * 5, (1,) * 3, (1, 1), (1, 1), (1, 1),
)


def rank(columns):
    """Sparse column elimination over Q."""
    basis = {}
    for col in columns:
        x = {i: Fraction(v) for i, v in col.items() if v}
        while x:
            i = min(x)
            pivot = x[i]
            if i not in basis:
                basis[i] = {k: v / pivot for k, v in x.items()}
                break
            for k, v in basis[i].items():
                y = x.get(k, 0) - pivot * v
                if y:
                    x[k] = y
                else:
                    x.pop(k, None)
    return len(basis)


def test_jets(delta, h):
    """Two trial operators, perturbed by units on both sides, on actual jets.

    With E=t d/dt use (1+t+t^2)(1+E^2)(1-2t) in the tree case
    and (1+t+t^2)t^(-1) E^2 (1-2t) on a cycle. These are models,
    not a calculation of the geometric operator on any given surface.
    """
    length = 9*h + 3
    out = length - delta

    def image(j):
        result = Counter()
        for k, coeff in ((j, 1), (j + 1, -2)):
            for l in range(3):
                target = k - delta + l
                if 0 <= target < out:
                    result[target] += coeff * (k*k + 1-delta)
        return result

    polys = [image(j) for j in range(length)]
    assert rank(polys) == out
    # Quotient numerator W_p by image of P at stage p. Compute the
    # rank of the transition by adjoining columns of the next numerator.
    for p in range(1, 7):
        cols = polys[h*p:]
        r0 = rank(cols)
        for jump in range(4):
            start = h * max(0, p + jump - 2)
            num = [{i: 1} for i in range(start, out)]
            r = rank(cols + num) - r0
            assert r == (min(p, 2)*h-delta, h-delta, 0, 0)[jump]


def check_residue(delta, h):
    """Use actual matrices of the restrictions of polynomials and derivatives.

    Compare the three jets, on Hochschild, negative cyclic and u times
    negative cyclic homology, and test the image in degrees 1 and 2.
    """
    # A change of volume by the unit 2-3t+5t^3 should not affect ranks.
    def change(j, bound):
        return {j+s: c for s, c in [(0, 2), (1, -3), (3, 5)] if j+s < bound}

    for bound in (h, 2*h-delta, h-delta):
        cols = [change(j, bound) for j in range(3*h+1)]
        assert rank(cols) == bound and all(not c for c in cols[bound:])
    # The B images of t^j and t^j e restrict to the two derivative blocks.
    cols = [{(b, j-1): j} if j < h else {}
            for b in range(2) for j in range(1, 2*h+2)]
    assert rank(cols) == 2*h-2
    if delta == 1:
        c = Fraction(10, 7)
        # Impose simultaneously a prescribed h-jet and value and first
        # derivative at c. This tests the interpolation in Proposition 7.5.
        cols = []
        for j in range(h+2):
            a = {j: 1} if j < h else {}
            a[h] = c**j
            a[h+1] = j*c**(j-1)
            cols.append(a)
        assert rank(cols) == h+2
        # Model P(g)=t^{-1}(t*d_t)^2 g on g=(t-c)^2 p,
        # which vanishes to order at least two at c.
        mat = []
        for j in range(h):
            mat.append({i-1: coef*i*i for i, coef in
                        ((j, c*c), (j+1, -2*c), (j+2, 1)) if 0 < i < h})
        assert rank(mat) == h-1


def curve_pages(n, delta, h):
    """Reconstruct dimensions from the filtered cohomology and exact couple."""
    def m(l, p, r):
        if not r:
            if not p:
                return (1, delta, n, 0, 0)[l]
            return (0, h-1, min(p, 2)*h - delta + n-1 + (p == 1),
                    (h-1)*(p >= 2), 0)[l]
        if l == 2 and r == 1:
            return (h-delta) if p else n
        return 0

    hh, maps = Counter(), [Counter() for _ in range(6)]
    for p in range(14):
        for l in range(4):
            i = 2*p-l
            g = m(l, p, 0)-m(l, p, 1)+m(l+1, p+1, 0)-m(l+1, p, 1)
            assert g >= 0
            hh[i] += g
            for r in range(1, 6):
                j = l+1
                d = m(j, p+1, r-1)-m(j, p, r)-m(j, p+1, r)+m(j, p, r+1)
                assert d >= 0 and (r <= 2 or d == 0)
                maps[r][i] += d
    for i in range(-3, 24):
        dim = h if i == -1 else (2*h+n-1 if i == 0 else 3*h+n-3)
        assert hh[i] == (dim if i >= -1 else 0)
        d1 = (n-1+delta if i % 2 else 2*h-2) if i >= 0 else 0
        d2 = h-delta if i % 2 and i >= -1 else 0
        assert (maps[1][i], maps[2][i]) == (d1, d2)
    return hh, maps


def ordinary(i, free, torsion):
    """Reduction modulo u, including the connecting summand."""
    return free[i] + sum(torsion[i, k]+torsion[i+2*k-1, k] for k in (1, 2))


def positive_disk(n, delta, h, a, sigma):
    # Fixed points of the positive quotient, through ordinary degree 23.
    D = 1 if h == 1 and delta else 2
    e = int(sigma and h >= 3)
    free = Counter({0: delta+e, 2: a-e})
    free[4-2*D] += 1
    assert sum(free.values()) == 1+a+delta
    torsion = Counter()
    for j in range(2, 27):
        torsion[j, 1] = n-1+delta if j % 2 else 2*h-2
        torsion[j, 2] = h-delta if j % 2 else 0
    torsion[3, D] -= 1
    torsion[3, 2] -= e
    torsion[3, 1] += e
    assert min(torsion.values()) >= 0
    for j in range(-1, 24):
        # Ordinary cone removes H^3 and 1 and adds the shifted kernel H^2.
        expected = [0, h, 2*h-2, 3*h+n-3+a, 3*h+n-4, 3*h+n-3][min(j+1, 5)]
        assert ordinary(j, free, torsion) == expected


def disk(n, b, delta, h):
    hh, maps = curve_pages(n, delta, h)
    # Remove n+1 trivial factors, shift, then add the exceptional cokernel.
    for i in range(24):
        total = hh[i-1] - (n+1)*(i == 1) + (2*b*h-n-1)*(i == 0)
        expected = [2*b*h-n-1+h, 2*h-2, 3*h+n-3][min(i, 2)]
        assert total == expected
        torsion = []
        for r in (1, 2):
            incoming = maps[r][i-2*r]
            torsion.append(incoming)
            total -= incoming + maps[r][i-1]
            assert total >= 0
        assert total == (2*b*h-n-1+delta)*(i == 0)
        if i < 2:
            assert torsion == [0, 0]
        elif i % 2:
            assert torsion == [n-1+delta, h-delta]
        else:
            assert torsion == [2*h-2, 0]


def open_model(n, b, a, sigma, h):
    """A finite, degree-balanced window in the zero weight calculation."""
    # A_0 of dimension N has its derivative land in a window of size N-1;
    # t A_0 is also taken with dimension N-1. P_Y maps a kernel into
    # the 2-form window of size N+1. No Euler characteristic of an
    # infinite-dimensional space is taken.
    for N in (4, 11, 23):
        m = b*h
        V11 = N + n-1 + a
        Y = {-1: N, 0: N+V11, 1: 2*(N-1), 2: N+1}
        kernel_r = {-1: N, 0: 2*(N-1)+a, 1: Y[1], 2: Y[2]}
        HH = {i: Y.get(i, 0)+kernel_r.get(i-1, 0)+(2*m-n-1)*(i == 0)
              for i in range(-1, 4)}
        D1 = Counter({-1: sigma, 0: 2*(N-1)+sigma, 1: 2*(N-1)})
        D2 = Counter({-1: N-sigma, 0: N-sigma})
        free = {i: HH[i]-D1[i]-D1[i-1]-D2[i]-D2[i-3] for i in HH}
        assert list(free.values()) == [0, 2*m+a-sigma, a-sigma, 1+sigma, 1+sigma]
        assert (free[0]+free[2], free[1]+free[3]) == (2*m+a+1, a+1)
        betti = {0: 2*m+a, 1: a, 2: 1, 3: 1}
        # Multiplicities of u in the elementary divisors of the lattice.
        val = {par: sum(i*(free[i]-betti[i]) for i in (par, par+2))//2
               for par in (0, 1)}
        assert list(val.values()) == [sigma, sigma]
        torsion = Counter()
        for j in HH:
            torsion[j, 1] = D1[j-1]
            torsion[j, 2] = D2[j-3]
        for par in (0, 1):
            torsion[par, 1] -= val[par]
            torsion[par+2, 2] += val[par]
        assert min(torsion.values()) >= 0
        for j in HH:
            assert ordinary(j, Counter(), torsion) == HH[j]-betti.get(j, 0)


if __name__ == "__main__":
    for delta in (0, 1):
        for h in (1, 2, 3, 5, 8):
            test_jets(delta, h)
        for h in range(1, 25):
            check_residue(delta, h)
    for (d, rho, a, _, _, count), mult in zip(table(), MULT, strict=True):
        n, b = len(mult), sum(mult)
        assert 2*b == count and n+a == 10-d and a == rho-1
        delta, sigma = int(d >= 5), int(d == 7)
        assert (max(mult) == 1) == bool(delta)
        for h in range(1, 25):
            disk(n, b, delta, h)
            positive_disk(n, delta, h, a, sigma)
            open_model(n, b, a, sigma, h)
            for mi in mult:
                if h*mi > 1:
                    # Vanishing threshold of Omega^2 on z^(h*mi)=0.
                    assert mi*(h-delta) >= h*mi-1 > 0
                    if mi > 1 or delta:
                        assert mi*(h-delta-1) < h*mi-1
            # The chosen component detects all h-delta residues.
            assert max((h*mi-2)//mi + 1 for mi in mult) == h-delta
    print("cyclic: 10 jet, 48 residue and 9 x 24 exact-couple, disk, open, lattice, positive and local checks")
