"""Reproduce the finite checks for the sharp monotone time-average bounds.

The sharp endpoint is obtained from a rank-one Schur complement and an
equality case in dimension two. The root certificate uses only outward
integer intervals (ivr.py) and a contraction on one six-dimensional box.
The propagation and the two-step limit are analytic arguments in the paper.
"""
from fractions import Fraction as Q
from math import isqrt

import numpy as np
import sympy as sp

from ivr import ONE, R, lagrange_tableau, ldl_pd

CENTER = tuple(map(Q, ("3.151242269476428638", "1.562358472964802824",
                       "0.541354457332579701", "0.119603700575539382",
                       "0.762492288792934025", "3.713107849977389501")))
RADIUS = Q("1e-16")
THREE = range(3)


def identity(n):
    return np.array([[R.q(int(i == j)) for j in range(n)] for i in range(n)], dtype=object)


def inverse(matrix):
    """Interval Gauss-Jordan elimination. Every pivot must exclude zero."""
    n = len(matrix)
    a = np.column_stack((matrix, identity(n)))
    for i in range(n):
        k = max(range(i, n), key=lambda j: abs(a[j, i].mid()))
        a[[i, k]] = a[[k, i]]
        a[i] = a[i] * a[i, i].inv()
        for j in range(n):
            if j != i:
                a[j] = a[j] - a[i] * a[j, i]
    return a[:, n:]


def infinity_norm(matrix):
    return max(sum(Q(max(abs(t.lo), abs(t.hi)), ONE) for t in row) for row in matrix)


def kernel_basis(k):
    z = R.q(0)
    return np.array([[-k[0, 1], -k[0, 2]], [k[0, 0], z], [z, k[0, 0]]], dtype=object)


def minor_values(k):
    return k[1:, 1:] * k[0, 0] - np.outer(k[1:, 0], k[0, 1:])


def pack(m, v):
    return np.array([m[0, 0], m[0, 1], m[1, 1], *np.diag(v)], dtype=object)


def equations(a, b, x, point):
    """The six polynomials and their Jacobian by directional products."""
    d = np.diag(point[:3])
    eta, t, s = point[3:]
    gram = np.array([[R.q(1), t], [t, s]], dtype=object)
    da = d @ a
    k = (da + da.T) / 2 - np.outer(b, b) - (d @ x @ d) * eta
    n = kernel_basis(k)
    v = a - (x @ d) * (2 * eta)
    f2 = n @ gram @ n.T
    result = pack(minor_values(k), v @ f2)
    cols = []
    for direction in identity(6):
        dd = np.diag(direction[:3])
        de, dt, ds = direction[3:]
        dg = np.array([[R.q(0), dt], [dt, ds]], dtype=object)
        u = dd @ a
        dk = ((u + u.T) / 2 - (d @ x @ d) * de
              - (dd @ x @ d + d @ x @ dd) * eta)
        dn = kernel_basis(dk)
        dv = -(x @ dd) * (2 * eta) - (x @ d) * (2 * de)
        df2 = dn @ gram @ n.T + n @ dg @ n.T + n @ gram @ dn.T
        dm = (dk[1:, 1:] * k[0, 0] + k[1:, 1:] * dk[0, 0]
              - np.outer(dk[1:, 0], k[0, 1:]) - np.outer(k[1:, 0], dk[0, 1:]))
        cols.append(pack(dm, dv @ f2 + v @ df2))
    return result, np.column_stack(cols), k, gram, v @ f2 @ v.T


def bracket_squared(name, value, lower, upper):
    assert (value - Q(lower)**2).pos() and (Q(upper)**2 - value).pos()
    print(f"{lower} < {name} < {upper}")


def sqrt_interval(value):
    """Integer square root at both ends, rounded out."""
    assert value.pos()
    return R(isqrt(value.lo*ONE), isqrt(value.hi*ONE)+1)


def sharp_stages(a, b, root):
    """One-step recovered and trial stage gains and their extremal multipliers.

    The exact eigenvector equation implies a null vector. Verify the leading
    five-dimensional restriction of the singular form, then the whole form
    at the second endpoint. Every scalar is an interval.
    """
    rad = inverse(a)
    pi = np.diag(b)
    e = identity(3)[1]
    w = np.outer(e, e)/rad[1, 1]
    ymap = w-a
    trace = (203+43*root)/225
    prod = (323+113*root)/4050
    eig = (trace+sqrt_interval(trace*trace-4*prod))/2
    bracket_squared("C_U", eig, "1.11895702044000", "1.11895702044001")
    bracket_squared("C_Y", 1/(rad[1, 1]*rad[1, 1]), "1.28989794855663", "1.28989794855664")
    for theta, lam in [(0, eig), (1, 1/(rad[1, 1]*rad[1, 1]))]:
        assert (2-lam).pos()
        out = ymap+theta*a
        if theta:
            p = e
        else:
            # First column of the adjugate of the symmetric pencil.
            l = out.T @ pi @ out - pi*lam
            p = np.array([l[1, 1]*l[2, 2]-l[1, 2]*l[2, 1],
                          l[1, 2]*l[2, 0]-l[1, 0]*l[2, 2],
                          l[1, 0]*l[2, 1]-l[1, 1]*l[2, 0]], dtype=object)
        y = ymap @ p
        f = rad @ y
        assert not y[2].contains(0)
        u = out @ p
        r = rad.T @ pi @ p
        d = np.diag([2*b[i]*u[i]/p[i] if i == 1 else -2*lam*r[i]/f[i] for i in THREE])
        assert all(t.pos() for t in np.diag(d))
        for beta, size in [(d @ rad, 5), (d, 6)]:
            off = a.T @ beta/2 - (a.T @ pi)*theta
            left = pi*lam - (a.T @ pi @ a)*theta**2
            right = (beta+beta.T)/2 - pi
            matrix = np.block([[left, off], [off.T, right]])
            assert ldl_pd(matrix[:size, :size])
            if size == 5:
                # A cross-check only. Exact singularity follows algebraically
                # from the pencil identity proved in the supplement.
                assert all(t.contains(0) for t in matrix @ np.r_[p, y])
        print(f"Sharp stage restriction and second endpoint, theta={theta} verified.")



def positive_rate_case(a, b):
    """Independent two-step example with rational slopes and positive rate.

    This lower check needs no optimizer or polynomial root. Evaluate both
    full coupled stage systems and all three observations at finite steps.
    """
    eps = Q("1e-18")
    unit = identity(2)
    a6 = np.kron(a, unit)
    rad = inverse(a)
    h = np.kron(np.diag(b), unit)
    rotation = np.array([[R.q(0), R.q(-1)], [R.q(1), R.q(0)]], dtype=object)
    j = np.kron(np.diag([R.q(Q(s)) for s in ("3.05195559", "3.17328559", "6.27858232")]), rotation)
    z = inverse(np.kron(rad, unit)+identity(6)*(eps*eps)-j) @ j @ a6
    p = inverse(h) @ z[4]
    norm2 = p @ h @ p
    assert norm2.pos()
    first = z @ p
    gain2 = (first[4:] @ first[4:])/norm2
    assert (gain2-Q("1.44576496318870")**2).pos()
    damping = np.diag([R.q(eps+1/eps), R.q(eps), R.q(eps+1/eps)])
    tail = inverse(rad+damping) @ rad @ np.array([R.q(1)]*3, dtype=object)
    second = np.kron(tail, first[4:])
    for name, head in [("recovered", first), ("trial", first+a6@p)]:
        def mean(v):
            return b @ v.reshape(3, 2)
        def rms2(metric):
            val = (head @ metric @ head)*eps + second @ metric @ second
            return val/((1+eps)*norm2)
        avg = (mean(head)*eps + mean(second))/(1+eps)
        for val, lower in [((avg @ avg)/norm2, "1.66238380366490"),
                           (rms2(np.kron(np.outer(b, b), unit)), "1.66238380366490"),
                           (rms2(h), "2.32215053452486")]:
            assert (val-Q(lower)**2).pos()
        print(f"Finite positive-rate lower checks ({name}) passed.")



def sharp_endpoint():
    root = isqrt(6 * ONE**2)
    assert root**2 < 6 * ONE**2 < (root + 1)**2
    z = R(root, root + 1)
    nodes = [(4-z)/10, (4+z)/10, R.q(1)]
    a = np.array(lagrange_tableau(nodes, R.q(1), R.q(0)), dtype=object)
    b = a[2]
    assert all(t.pos() for t in b)
    x = a @ np.diag([t.inv() for t in b]) @ a.T
    sharp_stages(a, b, z)
    positive_rate_case(a, b)
    point = [R.q(t) for t in CENTER]
    box = [R.span(t-RADIUS, t+RADIUS) for t in CENTER]
    f, jac, *_ = equations(a, b, x, point)
    _, whole, k, gram, vv = equations(a, b, x, box)
    p = inverse(jac)
    residual = infinity_norm((p @ f).reshape(6, 1))
    contraction = infinity_norm(identity(6) - p @ whole)
    assert residual < Q("1e-18")
    assert contraction < Q("1e-9")
    assert residual + contraction * RADIUS < RADIUS
    print("Center displacement and Lipschitz bound:", float(residual), float(contraction))
    assert all(t.pos() for t in box[:4]) and k[0, 0].pos()
    assert ldl_pd(gram) and all(t.pos() for t in np.diag(vv))
    # At zero the three vanishing minors force K = K[:,0] K[0,:]/K[0,0].
    # At the other endpoint check the Schur complement divided by kappa.
    d = np.diag(box[:3])
    eta = box[3]
    kappa = Q(9, 2)
    e = np.diag([R.q(0), R.q(0), R.q(1)])
    assert ldl_pd(d - e/kappa - (d @ x @ d)*(kappa*eta))
    factor2 = 1/(4*eta)
    bracket_squared("C_m", factor2, "1.44576496318870", "1.44576496318871")
    bracket_squared("C_mean", factor2*(7+2*z)/9, "1.66238380366490", "1.66238380366492")
    bracket_squared("C_stages", factor2*(8+2*z)/5, "2.32215053452486", "2.32215053452489")
    assert (factor2*((7+2*z)/9-Q(1, 9))-2).pos()
    assert (factor2*((8+2*z)/5-Q(1, 9))-2).pos()
    print("Root, endpoint multiplier, rank-two witness and injection margins verified.")



def reduce6(expr):
    """Expand a member of Q(sqrt(6)) in the power basis."""
    value = sp.expand(expr)
    if all(t.as_coeff_Mul()[1] in (1, sp.sqrt(6)) for t in sp.Add.make_args(value)):
        return value
    return sp.expand(sp.radsimp(value))


def positive(expr):
    value = reduce6(expr)
    b = value.coeff(sp.sqrt(6))
    a = value - b * sp.sqrt(6)
    assert a.is_Rational and b.is_Rational
    if b < 0:
        return bool(a > 0 and a*a > 6*b*b)
    if a < 0:
        return bool(b > 0 and 6*b*b > a*a)
    return bool(a > 0 or b > 0)


def posdef(matrix, label):
    matrix = matrix.applyfunc(reduce6)
    assert matrix == matrix.T
    assert all(positive(matrix[:j, :j].det()) for j in range(1, matrix.rows+1))
    print(label, "positive leading minors:", matrix.rows)


def zeros(matrix):
    assert not any(matrix.applyfunc(reduce6))


def exact_inverse(matrix):
    field = sp.polys.matrices.DomainMatrix.from_Matrix(matrix, extension=True).to_field()
    return field.inv().to_Matrix()


def exact_checks():
    r, root = sp.Rational, sp.sqrt(6)
    c = [(4-root)/10, (4+root)/10, r(1)]
    powers = sp.Matrix([[x**i for i in THREE] for x in c])
    primitive = sp.Matrix([[x**j/j for j in (1, 2, 3)] for x in c])
    a = (primitive * exact_inverse(powers)).applyfunc(reduce6)
    rad = exact_inverse(a)
    b = a[2, :].T
    pi = sp.diag(*b)
    assert sum(b) == 1 and b[2] == r(1, 9) and all(map(positive, b))
    stability = (pi*a+a.T*pi-b*b.T).applyfunc(reduce6)
    assert positive(stability[0, 0])
    zeros(stability[0, 0]*stability - stability[:, 0]*stability[0, :])
    weight = sp.diag(*(reduce6(bi/ci) for bi, ci in zip(b, c)))
    posdef(weight*rad + rad.T*weight, "Zero-rate uniqueness")
    w = sp.diag(0, 1/rad[1, 1], 0).applyfunc(reduce6)
    ymap = (w-a).applyfunc(reduce6)
    zeros(ymap*rad*sp.Matrix([0, 1, 0]))
    x = sp.Symbol("x")
    pencil = (ymap.T*pi*ymap-x*pi).applyfunc(reduce6)
    target = -pi.det()*x*(x**2-(203+43*root)*x/225+(323+113*root)/4050)
    assert sp.expand(pencil.det()-target) == 0
    assert reduce6(1/rad[1, 1]-(4+root)/5) == 0
    print("Stage characteristic equation and kernel identity verified.")
    v = (rad*sp.ones(3, 1)).applyfunc(reduce6)
    q = reduce6(v[1]/rad[1, 1])
    y = sp.Matrix([0, q, 0])
    assert reduce6(q+(12+18*root)/25) == 0
    assert reduce6(b[1]*q+(1+root)/3) == 0
    for name, e, beta2 in [("Mean", b*b.T, (7+2*root)/9), ("Stages", pi, (8+2*root)/5)]:
        coeff = [None, reduce6(e[1, 1]/rad[1, 1]), None]
        for i in (0, 2):
            coeff[i] = reduce6(q*(e[i, 1]-rad[1, i]*coeff[1])/(q*rad[i, 1]-v[i]))
        assert all(map(positive, coeff))
        diagonal = sp.diag(*coeff)
        matrix = (diagonal*rad + rad.T*diagonal - e).applyfunc(reduce6)
        posdef(matrix, f"{name} homogeneous")
        zeros(matrix*y - diagonal*v)
        assert reduce6((y.T*matrix*y)[0]-beta2) == reduce6(q*q*e[1, 1]-beta2) == 0
    trapezoids(a, b)


def trapezoids(a, b):
    """Clear denominators in the shrinking-step example."""
    x, rho = sp.symbols("x rho")
    r, z = sp.Rational, sp.sqrt(6)
    delta = 1+3*x/5+3*x**2/20+x**3/60
    s1 = 1+(2+z)*x/10+(1+z)*x*x/50
    s3 = 1-2*x/5+x*x/20
    t1 = (88-7*z)/360+(14-z)*x/120+x*x/60
    t3 = (16-z)/36+(3-8*z)*x/180
    sb = 1+x/10+x*x/60
    tb = (9+z)/36+(16-z)*x/240+(16-z)*x*x/2160
    system = sp.eye(3)+x*a
    adj = system.adjugate()
    assert sp.expand(system.det()-delta) == 0
    for col, defs in [(adj*sp.ones(3, 1), [s1, s3, sb]), (adj*a[:, 0], [t1, t3, tb])]:
        for value, expected in zip([col[0], col[2], (b.T*col)[0]], defs):
            assert sp.expand(value-expected) == 0
    for expr in [delta, s1, delta-s1, delta-s3, s1-(1-x)*delta, s3-(1-x)*delta,
                 t1, delta/5-t1, delta-x*t1, 2*delta/5-t3]:
        terms = sp.Poly(sp.expand(expr), x).all_coeffs()
        assert all(positive(a) or a == 0 for a in terms) and any(terms)
    assert sp.discriminant(s3, x) < 0 and positive(-t3.coeff(x))
    assert positive(r(".074")-t1.subs(x, 10)/delta.subs(x, 10))
    assert positive(-r(".014")-t3.subs(x, 10)/delta.subs(x, 10))
    assert r(".01")+r(".074")+r(".3")/99 < r(".09")
    assert r(".014")*(1-r(10, 9999))-r(".4")/99 > r(".0099")
    assert r(".0099")/r(".09") == r(".11")
    assert r(".0099")-r(".4")/99 > r(".0058")
    assert 2*(1+r(10000, 9999)) < r("4.002")
    assert sp.expand((rho+1)**2-4*rho*(1-x/2)*(1+rho*x/2)-(rho*x-rho+1)**2) == 0
    assert (r("1.44576496318871")*9)**2 < 32*r("2.3002")**2
    print("Scalar recurrence, tail estimates and growth-limited trapezoid identity verified.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    sharp_endpoint()
    exact_checks()
