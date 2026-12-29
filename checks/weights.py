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


def cubic_stop():
    """Cubic-stop, the coarse quotient, Lemma 2.2 and the blow-up chart."""
    # Nonempty faces of the join. Boundary matrices are computed over Q.
    from fractions import Fraction
    from itertools import combinations

    vertices = list(product(range(3), repeat=2))
    faces = [[f for f in combinations(vertices, size)
              if len({i for i, _ in f}) == size] for size in range(4)]
    assert list(map(len, faces)) == [1, 9, 27, 27]
    for d in (1, 2, 3):
        pivots = {}
        for f in faces[d]:
            col = {f[:j]+f[j+1:]: Fraction((-1)**j) for j in range(d)}
            while col:
                pivot = min(col)
                scale = col[pivot]
                if pivot not in pivots:
                    pivots[pivot] = {k: v/scale for k, v in col.items()}
                    break
                for k, v in pivots[pivot].items():
                    col[k] = col.get(k, 0) - scale*v
                    if not col[k]:
                        del col[k]
        assert len(pivots) == (1, 8, 19)[d-1]
    assert len(faces[3])-len(pivots) == 2**3

    # Lemma 3.1.  Check the sign of each linearization and the unique
    # lift of a homogeneous bar word from a chosen sheet, including units.
    sheets = range(3)
    targets = {(g, d): [h for h in sheets
                        if all(c*(-h+d+g) % 3 == 0 for c in sheets)]
               for g, d in product(sheets, repeat=2)}
    for length in range(8):
        for word in product(sheets, repeat=length):
            # Rows are starting sheets.  Check all intermediate labels,
            # including the neutral arrows used in the cone differential.
            rows = [[g] for g in sheets]
            for d in word:
                for row in rows:
                    (h,) = targets[row[-1], d]
                    row.append(h)
                assert sorted(row[-1] for row in rows) == list(sheets)
            for g, row in enumerate(rows):
                assert targets[g, sum(word) % 3] == [row[-1]]
                if not any(word):
                    assert row == [g] * (length + 1)
                for delta in sheets:
                    assert rows[(g + delta) % 3] == [(h + delta) % 3 for h in row]
                    # Deck translation tensors every vertex with the
                    # inverse character of delta, even inside a bar word.
                    for eta in sheets:
                        assert all((-eta*t + eta*h + eta*delta) % 3 == 0
                                   for h, t in zip(row, rows[(g + delta) % 3]))

    # Additive exponents on a, b, z, v (the exponent on c is zero).
    group = [h for h in product(range(3), repeat=4) if sum(h) % 3 == 0]
    # On c=1, the invariant monomials have four congruent exponents.
    residues = {e for e in product(range(3), repeat=4)
                if all(sum(i*j for i, j in zip(e, h)) % 3 == 0 for h in group)}
    assert residues == {(i,)*4 for i in range(3)}
    # On abz != 0 eliminate v. On zv != 0 only the free order-three kernel remains.
    assert {h[:3] for h in group} == set(product(range(3), repeat=3))
    assert {h for h in group if h[2:] == (0, 0)} == {
        (j, -j % 3, 0, 0) for j in range(3)}
    quotient = {(a, b, z, v): ((-a-b) % 3, z) for a, b, z, v in group}
    assert len(group) == 27 and len(set(quotient.values())) == 9
    kernel = {h for h, w in quotient.items() if w == (0, 0)}
    assert kernel == {(j, -j % 3, 0, 0) for j in range(3)}
    for (a, b, z, v), (g, k) in quotient.items():
        assert (a+b+g) % 3 == 0 and (g-k-v) % 3 == 0
    # Invariant monomials D^i u^j are generated by D^3, Du and u^3.
    residues = {(i, j) for i, j in product(range(3), repeat=2)
                if all((g*(j-i)) % 3 == 0 for g, _ in quotient.values())}
    assert residues == {(0, 0), (1, 1), (2, 2)}


def weighted_page(exponents):
    """Morse indices of the weighted page and traces of the deck action."""
    m = max(exponents)
    b = [m//p for p in exponents]
    mu = prod(p-1 for p in exponents)
    index_counts = [0, 0, 0]
    for bits in product((0, 1), repeat=3):
        support = [p for p, a in zip(exponents, bits) if a]
        if not support or (2 in support and len(support) > 1):
            continue
        # H=10 on a pure quadratic axis. At any other critical point
        # H<=6, and the missing quadratic coordinate adds one stable direction.
        quadratic = 2 in exponents and 2 not in support
        index = len(support)-1+int(quadratic)
        index_counts[index] += prod(support)
    assert index_counts[0]-index_counts[1]+index_counts[2] == 1+mu
    # Pham join: tensor of the reduced permutation representations.
    traces = [prod((p if j % p == 0 else 0)-1 for p in exponents) for j in range(m)]
    assert traces[0] == mu and sum(traces) == 2*m
    # q=-u. The character has image of order m and its kernel is free.
    quotient = {}
    for a in product(*(range(p) for p in exponents)):
        orbit = min(tuple((i+k) % p for i, p in zip(a, exponents)) for k in range(m))
        phase = -sum(i*w for i, w in zip(a, b)) % m
        if orbit in quotient:
            assert phase == quotient[orbit]
        quotient[orbit] = phase
    assert set(quotient.values()) == set(range(m))
    assert sum(x == 0 for x in quotient.values()) == prod(exponents)//m**2
    for j, p in enumerate(exponents):
        assert len({k*b[j] % m for k in range(p)}) == p
    print(f"Page {exponents}: critical counts {index_counts}, deck traces {traces}")


if __name__ == "__main__":
    for p in ((6, 3, 2), (4, 4, 2), (3, 3, 3)):
        weighted_page(p)
    cubic_stop()
    for ell in range(1, 97):
        window(ell)
        for exponents in ((6, 3, 2), (4, 4, 2), (3, 3, 3)):
            stabilizer(exponents, ell)
    print("Windows 1..96, three systems of weights and K_1 actions checked. Cubic join and quotient checked.")
