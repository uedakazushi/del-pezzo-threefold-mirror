"""Point pushing on thimbles and a finite check of the two-generator kernels.

Uses the Euler forms of the resolution models for matrix tests.  No assertion
that any particular system of paths is the resolution basis is needed.
"""
from sympy import eye, zeros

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


if __name__ == "__main__":
    for d, rho, _, rank, _, size in table():
        check_euler(d, rho, rank, size)
    print("Nine resolution models: row product, determinants and connectivity.")
    for h in range(2, 97):
        check_chords(h)
    total = sum(check_words(h, 8) for h in range(1, 14))
    print(f"Oriented chords for h=2..96. Kernels: {total} word/cover tests, h=1..13.")
