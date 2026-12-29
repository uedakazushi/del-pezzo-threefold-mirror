"""Local identities for Lemma 2.1 of cubic-stop.tex, with i_X omega = dH."""
import sympy as sp


def compression():
    xi, nu = sp.symbols("xi nu", real=True)
    R, a, radius = sp.symbols("R a radius", positive=True)
    theta = sp.Symbol("theta", real=True)
    norm = sp.sqrt(xi**2 + nu**2)
    t = norm/R
    h = sp.Function("h")
    slope = sp.diff(h(radius), radius).subs(radius, t)
    H = -nu*R*h(t)
    dx, dv = sp.diff(H, nu), -sp.diff(H, xi)
    assert sp.simplify(dx + R*h(t) + nu**2*slope/norm) == 0
    assert sp.simplify(dv - xi*nu*slope/norm) == 0
    assert sp.simplify(sum(x*sp.diff(H, x) for x in (xi, nu, R)) - 2*H) == 0
    assert sp.simplify((xi*sp.diff(H.subs(h(t), t), xi)
                        + nu*sp.diff(H.subs(h(t), t), nu))/2 + nu*norm) == 0
    x, y = -radius*sp.cos(theta), -radius*sp.sin(theta)
    q, p = -a*theta, -radius**2/(2*a)
    for v in (radius, theta):
        assert sp.trigsimp((x*sp.diff(y, v)-y*sp.diff(x, v))/2 - p*sp.diff(q, v)) == 0


def strip():
    # The primitive on the page may contain an arbitrary local exact term.
    p, q, u, v, r, k, w, c = sp.symbols("p q u v r k w c")
    coords = (p, q, u, v, r, k)
    T = sp.Function("T")(p, q, u, v, k, w)

    def grad(f):
        return sp.Matrix([sp.diff(f, a) for a in coords])

    def vanishes(column):
        return all(sp.expand(a) == 0 for a in column)

    lam = sp.Matrix([0, p, 0, u, (1-w)*k, -w*r]) + grad(sp.Function("F")(p, q, u, v))
    # B maps a column vector to contraction with d(lambda).
    B = lam.jacobian(coords) - lam.jacobian(coords).T
    Z = B.inv()*lam
    X = B.inv()*grad((c-T)*r*k)
    W = sp.Matrix([0, 0, 0, 0, T*r, -T*k])

    def relative_lie(A):
        return lam.diff(w) + lam.jacobian(coords)*A + A.jacobian(coords).T*lam

    assert vanishes(Z[-2:, :] - sp.Matrix([w*r, (1-w)*k]))
    assert vanishes(B*(X.subs(c, 1)-W) + relative_lie(W))
    assert vanishes(X.subs(r, 0) - sp.Matrix([0, 0, 0, 0, 0, (c-T)*k]))
    error = (Z.dot(grad(T))-1)*r*k
    assert vanishes(relative_lie(X) - grad(error))
    bracket = Z.diff(w) + Z.jacobian(coords)*X - X.jacobian(coords)*Z
    assert vanishes(B*bracket - grad(error))
    # On the end T=x, Z(x)=1 and partial_w x=x*k*partial_k x.
    assert sp.expand(T*k*sp.diff(T, k) + X.dot(grad(T)) - c*k*sp.diff(T, k)) == 0
    r0 = sp.exp(-w*T)*r
    K = sp.Function("cutoff")(r0)*r*k
    assert sp.simplify(Z.dot(grad(K)) - K
                       + w*r0*r*k*sp.diff(sp.Function("cutoff")(r), r).subs(r, r0)
                       * (Z.dot(grad(T))-1)) == 0


if __name__ == "__main__":
    compression()
    strip()
    print("Cubic stop: compression, polar primitive, relative Moser identities and cutoff checked.")
