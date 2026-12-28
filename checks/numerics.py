"""Exact arithmetic for the table of deformation types (Python 3, no packages)."""
from math import comb, prod


def complete_intersection_chi(weights, equations):
    """Degree times the third coefficient of the Chern series."""
    c = [1, 0, 0, 0]
    for w in weights:
        for i in range(3, 0, -1):
            c[i] += w * c[i - 1]
    for m in equations:
        for i in range(1, 4):
            c[i] -= m * c[i - 1]
    d, remainder = divmod(prod(equations), prod(weights))
    assert remainder == 0 and c[1] == 2
    return d, d * c[3]


def v5_chi(codim=3):
    """Schur integral on Gr(2,5) for the threefold or fourfold section."""
    assert codim in (2, 3)
    dim = 6 - codim
    # c(T)=(1+u)^5 (1+v)^5 / ((1-(u-v)^2)(1+u+v)^codim).
    value = 0
    for i in range(dim+1):
        for j in range(dim+1-i):
            for b in range((dim-i-j)//2+1):
                c = dim - i - j - 2*b
                coeff = (comb(5, i)*comb(5, j)*(-1)**c
                         * comb(codim-1+c, codim-1))
                # [u^4 v^3] u^i v^j (u-v)^(1+2b) (u+v)^(codim+c)
                for e in range(2 + 2*b):
                    if 0 <= 3-j-e <= codim+c:
                        value += (coeff * (-1)**e * comb(1+2*b, e)
                                  * comb(codim+c, 3-j-e))
    return value


def table():
    types = [
        complete_intersection_chi([1, 1, 1, 2, 3], [6]),
        complete_intersection_chi([1, 1, 1, 1, 2], [4]),
        complete_intersection_chi([1] * 5, [3]),
        complete_intersection_chi([1] * 6, [2, 2]),
        (5, v5_chi()),
    ]
    rows = [(d, 1, chi) for d, chi in types]
    rows += [(6, 2, 3 * 2), (6, 3, 2**3), (7, 2, 4 - 1 + 3), (8, 1, 4)]
    for d, rho, chi in rows:
        r = 2 + 2*rho - chi
        a, k = rho - 1, 10 - d - rho
        n = 2 * (12 - d) - chi
        assert n == r + 2*k + 2
        assert (9 - (a + k), 1 + a) == (d, rho)
        yield d, rho, a, k, r, n


if __name__ == "__main__":
    result = list(table())
    assert [row[-2] for row in result] == [42, 20, 10, 4] + [0]*5
    assert [row[-1] for row in result] == [60, 36, 24, 16, 10, 6, 4, 4, 4]
    assert len(set((row[2], row[3]) for row in result)) == 9
    print("d rho a k  r  N")
    for d, rho, a, k, r, n in result:
        print(f"{d} {rho:3} {a} {k} {r:2} {n:2}")
