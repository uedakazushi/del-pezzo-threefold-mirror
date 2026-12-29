"""Integral collar variations and the end invariants in boundary.tex."""
from collections import defaultdict
from math import prod

from sympy import Matrix, ZZ, eye, zeros
from sympy.matrices.normalforms import smith_normal_form

from numerics import table


def quotient(matrix):
    diag = [abs(int(t)) for t in smith_normal_form(matrix, domain=ZZ).diagonal() if t]
    return matrix.rows-len(diag), [t for t in diag if t > 1]


def blocks(a, b, c):
    return a.row_join(b).col_join(zeros(c.rows, a.cols).row_join(c))


def collar(n):
    rim = eye(n)[:, :2]
    return rim*Matrix([[0, 1], [-1, 0]])*rim.T


def partial_root(p):
    """An integral root model satisfying (4.2) and the h=1 freeness condition.

    These sample choices of off-diagonal lifts are not used in the proof.
    The signed double action for p=2 is the full matrix from Proposition 4.3.
    """
    s = 3 if p == 2 else 2
    rotate = zeros(p)
    for i in range(p):
        rotate[(i+1) % p, i] = 1
    # The last block is the cyclic augmentation ideal, in the difference basis.
    basis = eye(p)[:, 1:]-eye(p)[:, 0]*Matrix.ones(1, p-1)
    red = (rotate*basis)[1:, :]
    assert basis*red == rotate*basis
    g = Matrix.diag(*([rotate]*s), red)
    n = g.rows
    rim = zeros(n, 2)
    for j in range(2):
        rim[j*p:(j+1)*p, j] = Matrix.ones(p, 1)
    jmat = Matrix([[0, 1], [-1, 0]])
    variation = rim*jmat*rim.T
    r = rim*jmat*eye(n)[:, [0, p]].T
    r[s*p:, s*p:] = eye(p-1)
    root = blocks(eye(n), r, g)
    twist = blocks(eye(n), variation, eye(n))
    assert root**p == twist
    assert quotient(root-eye(2*n)) == (8, [])
    assert len((eye(n)-g).nullspace()) == s
    if p == 2:
        diagonal = Matrix.diag(g, g)
        assert diagonal**2 == eye(2*n) and diagonal*twist == twist*diagonal
    power = eye(2*n)
    for h in range(1, 65):
        power = power*root
        free, torsion = quotient(power-eye(2*n))
        if h % p:
            assert free == 8 and torsion == ([h]*2 if h > 1 else [])
        else:
            assert free == 2*n-2 and torsion == ([h//p]*2 if h > p else [])
        if p == 2 and h % 2 == 0:
            assert quotient(diagonal*power-eye(2*n)) == (4, [2, 2, 2*h, 2*h])


def classify():
    # Bucket by the end invariants, then test the effect of the filling Euler number.
    end = defaultdict(set)
    filled = {}
    for h in range(1, 65):
        def record(h1, b2, signature, mu, euler, name):
            key = (h1, b2, signature, mu)
            end[key].add((name, h))
            assert (key, euler) not in filled
            filled[key, euler] = (name, h)

        for d, rho, a, k, b3, count in table():
            n = 11-d
            free, torsion = quotient(h*collar(n))
            assert free+n == 20-2*d
            assert prod(torsion) == h*h
            record(d == 8, free+n, 0, (1+int(d == 8))*h, -h*count, (d, rho))
        for p in (2, 3):
            if h % p:
                neg = 9-(6-p)
                pos = (1 if p == 2 else 0)
                record(False, 2+neg+pos, abs(neg-pos), h, -8*h, ('root', p))
        if h % 2 == 0:
            record(False, 4, 0, 4*h, -8*h, ('twisted', 8))

    shared = [v for v in end.values() if len(v) > 1]
    assert len(shared) == 64
    for group in shared:
        assert {t for t, h in group} == {(6, 2), (6, 3)}
        assert len({h for t, h in group}) == 1
    print("End invariants up to winding 64:", len(end), "boundaries and",
          len(filled), "filling types. Only the two degree-six rows coincide.")


if __name__ == '__main__':
    for exponent in (2, 3):
        partial_root(exponent)
    classify()
