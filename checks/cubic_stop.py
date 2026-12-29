"""Local identities for the strip, the stops and the rotation of cubic-stop.tex, with i_X omega = dH."""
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

    # Sector for a disk with three marked points: factor 2 and angular factor 1/4.
    u, v = -2*radius*sp.cos(theta/4), -2*radius*sp.sin(theta/4)
    for w in (radius, theta):
        assert sp.trigsimp(u*sp.diff(v, w)-v*sp.diff(u, w)
                           - x*sp.diff(y, w)+y*sp.diff(x, w)) == 0
    assert sp.simplify(2*sp.E*(4/sp.E)-8) == 0
    assert 2*sp.pi/3 > sp.pi/4

    # At a negative real input -d with d > 2R, xi(t)=-d exp(t).
    d, time = sp.symbols("d time", positive=True)
    ray = -d*sp.exp(time)
    field = dx.subs(h(t), t).subs({nu: 0, xi: ray})
    assert sp.simplify(field-sp.diff(ray, time)) == 0


def markings():
    y, k, tau, ell = sp.symbols("y k tau ell", positive=True)
    # Inward and reflected strips after shrinking the source.
    a = tau + (1-2*tau)*y
    b = k/(1-2*tau)
    for sign in (1, -1):
        q = (1-sign)/2 + sign*ell*a
        p = sign*b/ell
        assert sp.simplify(p*sp.diff(q, y)-k) == 0
        assert sp.simplify(p*sp.diff(q, k)) == 0
    assert sp.simplify(a.subs(y, 1-y)-(1-a)) == 0

    # Half turn on the base of the cubic, deck transformation on return.
    r = (1 + sp.I*sp.sqrt(3))/2
    zeta = (-1 + sp.I*sp.sqrt(3))/2
    assert sp.expand(r**3) == -1 and sp.expand(r*r) == zeta
    assert sp.expand(zeta**3) == 1
    # If 2R = shift b and 3R = shift (sum a_i - 1), take the difference.
    a0, a1, a2, shift, power = sp.symbols("a0 a1 a2 shift power")
    T = [s - power for s in (a0, a1, a2)]
    assert sp.expand((sum(T)-1)+(2*power-shift)
                     - (a0+a1+a2-1-shift-power)) == 0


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
    markings()
    strip()
    print("Cubic stop: compression, markings, rotation, relative Moser identities and cutoff checked.")
