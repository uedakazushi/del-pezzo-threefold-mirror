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

    # Disk collar. The coordinate p0 is fixed while the boundary graph shrinks.
    x, p0 = sp.symbols("x p0", real=True)
    q = sp.exp(-x)
    p = sp.exp(2*x)*p0
    for w in (x, p0):
        assert sp.simplify(2*p*sp.diff(q, w) + q*sp.diff(p, w)
                           - sp.exp(x)*sp.diff(p0, w)) == 0
    q0, eta, ell_delta = sp.symbols("q0 eta ell_delta", positive=True)
    v = sp.symbols("v", real=True)
    eps = eta*q0**2/ell_delta
    side, front = -(1-v)*eps, v*sp.pi
    gap = sp.expand(front - side)
    assert sp.diff(gap, v, 2) == 0
    assert gap.subs(v, 0) == eps and gap.subs(v, 1) == sp.pi
    assert (side.subs(v, 1), front.subs(v, 1)) == (0, sp.pi)

    # Half turn on the base of the cubic, deck transformation on return.
    r = (1 + sp.I*sp.sqrt(3))/2
    zeta = (-1 + sp.I*sp.sqrt(3))/2
    assert sp.expand(r**3) == -1 and sp.expand(r*r) == zeta
    assert sp.expand(zeta**3) == 1
    # Lift the squared phase along a path rather than reading its end value.
    phase = (sp.exp(sp.pi*sp.I*v/3)**3)**2
    winding = sp.integrate(sp.simplify(sp.diff(phase, v)/phase), (v, 0, 2))/(2*sp.pi*sp.I)
    assert winding == 2
    s, t = sp.symbols("s t")
    assert sp.solve([s+t+winding, t-s], (s, t)) == {s: -1, t: -1}
    # If 2R = shift b and 3R = shift (sum a_i - 1), take the difference.
    a0, a1, a2, shift, power = sp.symbols("a0 a1 a2 shift power")
    T = [s - power for s in (a0, a1, a2)]
    assert sp.expand((sum(T)-1)+(2*power-shift)
                     - (a0+a1+a2-1-shift-power)) == 0


def triangle():
    # Test the order and signs in the arrow model over one point.
    # Matrices Y -> X for J0, J1, J2 after choosing the triangle shifts.
    arrows = [sp.zeros(1, 0), sp.eye(1), sp.zeros(0, 1)]

    def hom_degrees(phi, psi):
        # Hom in degrees 0 and 1 is the kernel and cokernel of
        # (f,g) -> f*phi - psi*g, using column-major vectorization.
        def kron(a, b):
            rows, cols = a.rows*b.rows, a.cols*b.cols
            if rows == 0 or cols == 0:
                return sp.zeros(rows, cols)
            return sp.kronecker_product(a, b)

        f_part = kron(phi.T, sp.eye(psi.rows))
        g_part = kron(sp.eye(phi.cols), psi)
        diff = f_part.row_join(-g_part)
        rank = diff.rank()
        return diff.cols-rank, diff.rows-rank

    dims = [[hom_degrees(a, b) for b in arrows] for a in arrows]
    H, E, Z = (1, 0), (0, 1), (0, 0)
    assert dims == [[H, H, Z], [Z, H, H], [E, Z, H]]
    # Forgetting the third stop is evaluation at X in this model.
    # The canonical J0 -> J1 on X is the identity, thus its fiberwise
    # cokernel has Y=k and X=0, the marked third object.
    f, g = sp.eye(1), sp.zeros(1, 0)
    assert f*arrows[0] == arrows[1]*g
    assert (f.rows-f.rank(), g.rows-g.rank()) == arrows[2].shape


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
    # Implicit end coordinate x from F(phi_M^(-x)b, exp(-(1-w)x)k)=0.
    x = sp.Function("x")(p, q, u, v, k, w)
    E = k*sp.diff(x, k)
    # Test both implicit derivatives for a general boundary F(b0,k0),
    # with b0 encoded by a local flow coordinate s-x.
    s = sp.Symbol("s")
    cutoff_level = sp.Function("F_D")(s-x, sp.exp(-(1-w)*x)*k)
    d_x = cutoff_level.diff(x)
    partial_k = cutoff_level.diff(k).subs(sp.diff(x, k), 0)
    partial_w = cutoff_level.diff(w).subs(sp.diff(x, w), 0)
    assert sp.simplify(partial_w - x*k*partial_k) == 0
    assert sp.simplify(d_x + cutoff_level.diff(s) + (1-w)*k*partial_k) == 0
    cutoff = sp.Function("time_cutoff")(x)
    slope = cutoff.diff(x)
    field = B.inv()*grad((c-cutoff)*r*k)

    def transport(f):
        value = f.diff(w) + field.dot(grad(f))
        return sp.expand(value.subs(sp.diff(x, w), x*E))

    assert transport(x) == sp.expand((x+c-cutoff)*E)
    assert transport(sp.log(r)-w*cutoff) == sp.expand(-c+slope*(1-w*(x+c-cutoff))*E)
    assert sp.expand(T*k*sp.diff(T, k) + X.dot(grad(T)) - c*k*sp.diff(T, k)) == 0
    r0 = sp.exp(-w*T)*r
    K = sp.Function("cutoff")(r0)*r*k
    assert sp.simplify(Z.dot(grad(K)) - K
                       + w*r0*r*k*sp.diff(sp.Function("cutoff")(r), r).subs(r, r0)
                       * (Z.dot(grad(T))-1)) == 0


def moving_stop():
    # Cartan's formula for a moving coordinate map, with no linearity assumption.
    t, x, y = sp.symbols("t x y")
    u = sp.Function("u")(t, x, y)
    v = sp.Function("v")(t, x, y)
    A = sp.Function("A")(u, v)
    B = sp.Function("B")(u, v)

    def pullback(a):
        return A*u.diff(a)+B*v.diff(a)

    for z in (x, y):
        contraction = (B.diff(u)-A.diff(v))*(u.diff(t)*v.diff(z)-v.diff(t)*u.diff(z))
        assert sp.expand(pullback(z).diff(t)-pullback(t).diff(z)-contraction) == 0

    # Cone over xi=-d. The contact coordinate is y and the Liouville time is x.
    d, g = sp.symbols("d g", positive=True)
    xi, nu = -d*sp.exp(x/2), -2*y*sp.exp(x/2)/d
    for z in (x, y):
        assert sp.simplify((xi*nu.diff(z)-nu*xi.diff(z))/2-sp.exp(x)*y.diff(z)) == 0
    assert sp.simplify(g*sp.exp(x-sp.log(g))-sp.exp(x)) == 0
    h = sp.Function("h")(t, y)
    H = -sp.exp(x)*h
    assert sp.simplify(-H.diff(x)-sp.exp(x)*h) == 0


if __name__ == "__main__":
    compression()
    markings()
    triangle()
    strip()
    moving_stop()
    print("Cubic stop: compression, markings, graded rotation, arrow model, Moser flow, width and stop transport checked.")
