"""Independent finite calculations for the marked nodal disk in thimbles.tex.

Construct the graded path category directly from ordered pairs of edges
in a simple covering. Compute total Hom complexes between arcs and
boundary objects; no symbolic geometry or Floer identification is assumed.
"""
from collections import Counter
from fractions import Fraction
from itertools import permutations, product


def matrix_rank(matrix):
    """Row rank over Q by sparse Gaussian elimination."""
    pivots = {}
    for line in matrix:
        row = Counter({j: Fraction(a) for j, a in line.items() if a})
        while row:
            lead = min(row)
            if lead not in pivots:
                pivots[lead] = {j: a/row[lead] for j, a in row.items()}
                break
            factor = row[lead]
            for j, a in pivots[lead].items():
                row[j] -= factor*a
                if not row[j]:
                    del row[j]
    return len(pivots)


def concatenate(f, g):
    """Products g after f. -1 is the identity, None is the zero map."""
    if f == -1 or f == g:
        return g
    return f if g == -1 else None


def sign(k):
    return 1 if k % 2 == 0 else -1


def cohomology(source, target, ends):
    """Objects consist of shifted edges and adjacent differential labels."""
    X, dx = source
    Y, dy = target
    degree = {}
    for i, (a, s) in enumerate(X):
        for j, (b, t) in enumerate(Y):
            if a > b:
                continue
            colors = {-1} if a == b else ends[a] & ends[b]
            for p in colors:
                degree[i, j, p] = int(a//2 != b//2) + s-t
    matrix = {}
    for k, m in degree.items():
        i, j, p = k
        a, s = X[i]
        b, t = Y[j]
        column = Counter()
        if j < len(dy):
            c = concatenate(p, dy[j])
            if c is not None:
                # (e_ut x g)(e_ts x f) = (-1)^(|g|(s-t)) e_us x gf
                g = int(b//2 != Y[j+1][0]//2)
                column[i, j+1, c] += sign(g*(s-t))
        if i > 0:
            c = concatenate(dx[i-1], p)
            if c is not None:
                g = int(a//2 != b//2)
                column[i-1, j, c] -= sign(m+g*(X[i-1][1]-s))
        assert all(degree[h] == m+1 for h in column)
        matrix[k] = column
    for column in matrix.values():
        square = Counter()
        for k, a in column.items():
            for h, b in matrix[k].items():
                square[h] += a*b
        assert not any(square.values())
    ranks = Counter()
    for m in set(degree.values()):
        ranks[m] = matrix_rank(matrix[k] for k in matrix if degree[k] == m)
    betti = {m: d-ranks[m]-ranks[m-1]
             for m, d in Counter(degree.values()).items()}
    assert all(v >= 0 for v in betti.values())
    return {m: v for m, v in betti.items() if v}


def check_order(order):
    n = len(order)
    # The two sheets of each transposition are adjacent nodes, with
    # the same pair of nodes occurring twice as components when n=2.
    ends = [{i, (i+1) % n} for i in order for _ in range(2)]
    assert n-len(ends) == -n  # Riemann-Hurwitz with n boundary circles
    objects = [([(i, 0)], []) for i in range(2*n)]
    links = []
    for p in range(n):
        sheet = p
        faces = []
        trace = [p]
        for k, pair in enumerate(ends):
            if sheet in pair:
                sheet, = pair - {sheet}
                trace.append(sheet)
                faces.append(k)
        assert sheet == p and len(faces) == 4 and trace[2] == p
        assert trace[1] != p and trace[3] != p
        assert (trace[1] == trace[3]) == (n == 2)
        assert faces == [k for k, e in enumerate(ends) if p in e]
        # The four graded summands of the link (A[1],B,C,D[-1]).
        X = list(zip(faces, (1, 0, 0, -1)))
        dx = trace[1:-1]
        for j, (a, s) in enumerate(X[:-1]):
            b, t = X[j+1]
            assert dx[j] in ends[a] & ends[b]
            assert int(a//2 != b//2)+s-t == 1
        assert all(concatenate(f, g) is None for f, g in zip(dx, dx[1:]))
        links.append((X, dx))
    for p, q in product(range(n), repeat=2):
        expected = {0: 1, 3: 1} if p == q else {}
        assert cohomology(links[p], links[q], ends) == expected
    for p, link in enumerate(links):
        for j, arc in enumerate(objects):
            left = cohomology(arc, link, ends)
            right = cohomology(link, arc, ends)
            assert sum(left.values()) == int(p in ends[j])
            assert {3-m: v for m, v in left.items()} == right
            if n == 2:
                assert left == cohomology(arc, links[1-p], ends)
        assert cohomology(objects[link[0][-1][0]], link, ends) == {1: 1}
    return len(objects), n


def pentagon():
    """I_5. Quotient by the radical, affine shift and local orders."""
    vertices = range(5)
    simple = range(4)
    # The images of t_i modulo e in coordinates t_0,...,t_3.
    t = [tuple(int(i == j) - int(i == 4) for j in simple)
         for i in vertices]

    def discriminant(a):
        return sum((i+1)*ai for i, ai in enumerate(a)) % 5

    pairing = [[-2 if j == i else int((j-i) % 5 in (1, 4))
                for j in simple] for i in vertices]
    assert not any(discriminant(row) for row in pairing)
    assert {discriminant(a) for a in t} == set(vertices)
    # Reflections in each of the five roots preserve the discriminant.
    for i in vertices:
        for a in t:
            m = sum(x*y for x, y in zip(a, t[i]))
            assert discriminant([x+m*y for x, y in zip(a, pairing[i])]) == discriminant(a)

    rotations = set()
    parity_checks = 0
    for eps, c in product((1, -1), vertices):
        b = [(eps*i+c) % 5 for i in vertices]
        # Pullback of the first fundamental weight.
        assert discriminant([t[b[j]][0] for j in simple]) == eps % 5
        if eps == 1:
            rotations.add(discriminant([int(b[j] == 4) for j in simple]))
        for state in product((0, 1), repeat=5):
            # A node is labelled by its first endpoint in positive order.
            orders = [(i, (i+1) % 5)[::1-2*state[i]] for i in vertices]
            target = {frozenset(edge): j for j, edge in enumerate(orders)}
            fixed = []
            for i, edge in enumerate(orders):
                image = tuple(b[x] for x in edge)
                j = target[frozenset(image)]
                odd = int(image != orders[j])
                assert odd == (state[i] ^ state[j] ^ (eps < 0))
                if i == j:
                    fixed.append(odd)
                parity_checks += 1
            if eps < 0:
                assert fixed == [1]
    assert rotations == set(vertices)
    print(f'I_5: {len(rotations)} discriminant classes for rotations, '
          f'{parity_checks} local orders under dihedral symmetries.')


def main():
    for n in range(2, 6):
        results = Counter(check_order(order) for order in permutations(range(n)))
        assert set(results) == {(2*n, n)}
        print(f'I_{n}: {sum(results.values())} orders, {2*n} arcs, '
              f'{n} orthogonal boundary objects in degrees 0 and 3.')
    pentagon()
    # Coefficient fields for the two geometrically non-split rows.
    assert [a*a-4*b for a, b in [(1, 1), (1, -1)]] == [-3, 5]


if __name__ == '__main__':
    main()
