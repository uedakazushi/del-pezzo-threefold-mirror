"""Point pushing on thimbles and a finite check of the two-generator kernels.

Uses the Euler forms of the resolution models for matrix tests.  No assertion
that any particular system of paths is the resolution basis is needed.
"""
from functools import lru_cache
from math import gcd

from sympy import Matrix, eye, zeros, ones, kronecker_product, divisors, mobius

from fibres import intersections
from lattices import resolution_basis
from numerics import table


def check_euler(d, rho, rank, size):
    Q, _ = intersections(d, rho)
    _, _, _, A = resolution_basis(Q)
    assert A.shape == (size, size)
    I = eye(size)
    C = -A.inv()*A.T
    assert (C-I).rank() == rank and (C-I)**2 == zeros(size)
    for t in (-1, 2, -3):
        B = A+t*A.T
        assert B.det(method="domain-ge") == (1-t)**size
        # Apply g_l through g_1 in order, directly by row operations.
        P = I.copy()
        for i in reversed(range(size)):
            P[i, :] -= B[i, :]*P
        assert P == t*C
    # Every vertex can be reached along nonorthogonal edges.
    adj = A+A.T
    reached, todo = {0}, [0]
    while todo:
        i = todo.pop()
        for j in range(size):
            if j not in reached and adj[i, j]:
                reached.add(j)
                todo.append(j)
    assert len(reached) == size
    check_cabling(A)


def mutate_word(A, word):
    """Update an Euler matrix by a change of basis at each left mutation."""
    size = A.rows
    basis = eye(size).tolist()
    gram = A.tolist()

    def replace_pair(row, j, coefficient):
        row[j], row[j+1] = row[j+1]-coefficient*row[j], row[j]

    for j in word:
        assert gram[j+1][j] == 0
        c = gram[j][j+1]
        for row in basis:
            replace_pair(row, j, c)
        for row in gram:
            replace_pair(row, j, c)
        gram[j], gram[j+1] = [b-c*a for a, b in zip(gram[j], gram[j+1])], gram[j]
    P = Matrix(basis)
    assert P.T*A*P == Matrix(gram)
    return P, Matrix(gram)


def check_cabling(A):
    """Compare the two ways to rotate two copies and their individual flags."""
    l = A.rows
    I = eye(l)
    B = A+A.T
    N = -A.inv()*B
    assert not N.is_zero_matrix and B*N == zeros(l)
    pair = A.row_join(B).col_join(zeros(l).row_join(A))
    # Unshifted left mutations give the Serre functor. The marked page
    # forces S[-1], so this word alone has the opposite sign on K_0.
    serre, after = mutate_word(A, list(reversed(range(l-1)))*l)
    assert after == A and serre == A.inv()*A.T
    omega = -serre
    assert omega == I+N and B*omega == B and B*serre == -B
    # The j-th strand of the second copy passes all strands of the first.
    exchange = [i for j in range(l) for i in reversed(range(j, j+l))]
    R, after = mutate_word(pair, exchange)
    assert after == pair and R == N.row_join(I).col_join(I.row_join(zeros(l)))
    full = kronecker_product(eye(2), omega)*R**2
    assert full == eye(2*l)+kronecker_product(ones(2), N)
    assert pair*full == -pair.T
    # A nonzero N prevents equality of separate rotations with the full twist.
    assert R**2 != eye(2*l)
    assert full*I.col_join(-I) == I.col_join(-I)


def check_framed_pure(h):
    """Represent Z[n]/(n^2) faithfully using two by two integral matrices."""
    n = Matrix([[0, 1], [0, 0]])
    J = eye(2*h)
    betas, taus = [], []
    for j in range(h):
        tau = J.copy()
        tau[2*j, 2*j+1] = 1
        taus.append(tau)
        if j+1 < h:
            g = J.copy()
            g[2*j:2*j+4, 2*j:2*j+4] = n.row_join(eye(2)).col_join(eye(2).row_join(zeros(2)))
            betas.append(g)
    z = J
    for i, g in enumerate(betas):
        z = z*g
        for j, f in enumerate(betas):
            if abs(i-j) == 1:
                assert g*f*g == f*g*f
            else:
                assert g*f == f*g
        for j, f in enumerate(taus):
            other = 2*i+1-j if j in (i, i+1) else j
            assert g*f == taus[other]*g
    full = z**h
    for f in taus:
        full = full*f
    assert full == J+kronecker_product(ones(h), n)
    # The vector of all ones is the only relation among the pure
    # generators on the span of differences. Do this over Q.
    if h == 1:
        return
    differences = eye(h)[:, :h-1]
    differences[h-1, :] = -ones(1, h-1)
    test = kronecker_product(differences, eye(2))
    generators = taus.copy()
    for i, g in enumerate(betas):
        pair = g**2
        for j in range(i+1, h):
            elementary = zeros(h)
            elementary[i, j] = elementary[j, i] = 1
            assert pair == J+kronecker_product(elementary, n)
            generators.append(pair)
            if j+1 < h:
                pair = betas[j]*pair*betas[j].inv()
    cols = [((g-J)*test).reshape(4*h*(h-1), 1) for g in generators]
    comparison = Matrix.hstack(*cols)
    assert comparison*ones(len(cols), 1) == zeros(comparison.rows, 1)
    assert comparison.rank() == h*(h+1)//2 - 1


def shift(v, k):
    k %= len(v)
    return v[-k:]+v[:-k]


def apply(letter, v):
    """The two-generator matrix in pencil-actions, or its inverse over Z[t]/(t^h-1); v is a column."""
    x, y = v
    if letter == 1:
        return tuple(-a-2*b for a, b in zip(shift(x, 1), y)), y
    if letter == -1:
        return shift(tuple(-a-2*b for a, b in zip(x, y)), -1), y
    if letter == 2:
        return x, shift(tuple(-2*a-b for a, b in zip(x, y)), 1)
    assert letter == -2
    return x, tuple(-2*a-b for a, b in zip(x, shift(y, -1)))


def reduced_product(form, letter, exponent):
    i = abs(letter)
    k = 1 if letter > 0 else -1
    if form and form[-1][0] == i:
        k += form[-1][1]
        form = form[:-1]
    if exponent is not None:
        k %= exponent
    return form + ((i, k),) if k else form


def check_words(h, depth):
    """Enumerate freely reduced words and compare each action with normal form."""
    exponent = 2*h if h % 2 else None
    one, zero = (1,)+(0,)*(h-1), (0,)*h
    identity = ((one, zero), (zero, one))
    count = 0
    stack = [(0, 0, (), identity)]
    while stack:
        length, last, form, matrix = stack.pop()
        assert (matrix == identity) == (not form)
        count += 1
        if length == depth:
            continue
        for letter in (1, -1, 2, -2):
            if letter != -last:
                stack.append((length+1, letter,
                              reduced_product(form, letter, exponent),
                              tuple(apply(letter, v) for v in matrix)))
    assert count == 2*3**depth - 1
    # Also check the first return time past the word length cutoff.
    for letter in (1, 2):
        matrix = identity
        for k in range(1, 2*h+1):
            matrix = tuple(apply(letter, v) for v in matrix)
            assert (matrix == identity) == (k == exponent)
    return count


def check_chords(h):
    # j0, i0, j1, i1, ... counterclockwise. A point of the other
    # oriented chord going from the shorter arc to its complement
    # contributes +1 to the intersection with i0 -> i1.
    def inside(p):
        return 0 < (p-1) % (2*h) < 2

    signs = [int(inside(2*k))-int(inside(2*k+2)) for k in range(h)]
    assert signs == [-1, 1]+[0]*(h-2)


@lru_cache(maxsize=None)
def root_multiplicities(n, trace_by_order):
    """Fourier inversion over the integers, grouping equal-order characters."""
    ds = divisors(n)
    result = {}
    for order in ds:
        j = n//order
        total = 0
        for c in ds:
            # Sum of the jth powers of all primitive cth roots of unity.
            ramanujan = sum(u*int(mobius(c//u)) for u in divisors(gcd(c, j)))
            total += trace_by_order[c-1]*ramanujan
        assert total >= 0 and total % n == 0
        result[order] = total//n
    assert sum(result[n//gcd(n, j)] for j in range(n)) == trace_by_order[0]
    return result


def check_roots(d, l, hmax):
    """Use fixed coordinate axes on the affine, once-filled disk."""
    rows = {1: (8, 9, 10, 10, 11), 2: (8, 9, 10), 3: (8, 9), 4: (8,)}
    m = 1+len(rows[d])
    p = {1: (6, 3, 2), 2: (4, 4, 2), 3: (3, 3, 3)}.get(d)
    weights = tuple(m//u for u in p) if p is not None else (1,)*4
    # j=None is the constant term on u=1. In degree four the second
    # quadric has a nonzero constant and no nontrivial fixed axis.
    models = [(m, None)]
    if p is not None:
        models.extend((m-w, j) for j, w in enumerate(weights))

    for e in range(1, m+1):
        assert l % e == 0
        assert any(R % e == 0 for R, _ in models)
        for R, j in models:
            if R % e or e == 1:
                continue
            fixed = [i for i, w in enumerate(weights) if w % e == 0]
            if fixed:
                assert len(fixed) == 1 and j in (None, fixed[0])
                chi = p[fixed[0]]
            else:
                chi = int(j is not None)
            assert 12-d-chi == rows[d][e-2]

    def trace(n, h):
        def value(c):
            b = c//gcd(c, h)
            if c == 1:
                return l*h
            return 0 if b == 1 else rows[d][b-2]
        return tuple(value(c) if n % c == 0 else 0 for c in range(1, n+1))

    for h in range(1, hmax+1):
        admissible = {n for R, _ in models for n in divisors(R*h)}
        assert admissible == {n for n in range(1, m*h+1) if n//gcd(n, h) <= m}
        for n in admissible:
            e = n//gcd(n, h)
            t = trace(n, h)
            lifted = root_multiplicities(n, t)
            base = root_multiplicities(e, trace(e, 1))
            for order, mult in lifted.items():
                assert mult == l*h//n + (base[order]-l//e if e % order == 0 else 0)
            if n > 1:
                assert all(t[c-1] < l for c in divisors(n) if c > 1)
                assert (t[n-1] > 0) == (h % n != 0)


if __name__ == "__main__":
    for d, rho, _, rank, _, size in table():
        check_euler(d, rho, rank, size)
        if d <= 4:
            check_roots(d, size, 96)
    print("Finite symmetries: fixed axes, root orders and multiplicities for h=1..96.")
    print("Nine resolution models: row product, determinants, connectivity and cabling.")
    for h in range(1, 11):
        check_framed_pure(h)
    print("Framed braid relations, total twist and kernel on differences for h=1..10.")
    for h in range(2, 97):
        check_chords(h)
    total = sum(check_words(h, 8) for h in range(1, 14))
    print(f"Oriented chords for h=2..96. Kernels: {total} word/cover tests, h=1..13.")
