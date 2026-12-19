"""Exact algebra in the sharp real Radau run estimate.

The analytic representation, passage to matrices and limiting arguments
are proved in the article. All tests below use exact rational or quadratic
number arithmetic. There are no maximization grids or fitted directions.
"""

from math import prod
from sympy import I, Matrix, Poly, Rational as R, cancel, diag, diff, expand, eye, oo, sqrt, symbols


def positive_on_box(expr, *intervals):
    """Sufficient strict sign test by mapping the whole box to positive orthants.

    Substitute u=(lo+hi*v)/(1+v) independently in each coordinate and
    clear denominators. Positive coefficients include all boundary faces.
    """
    axes = [item[0] for item in intervals]
    poly = Poly(expr, *axes, domain="QQ")
    for axis, lo, hi in intervals:
        assert lo < hi
        degree = poly.degree(axis)
        terms = Poly(poly.as_expr(), axis).all_coeffs()
        poly = Poly(sum(coef * (lo + hi*axis)**(degree-j) * (1+axis)**j
                        for j, coef in enumerate(terms)), *axes, domain="QQ")
        assert poly.degree(axis) == degree
    assert len(poly.terms()) == prod(d+1 for d in poly.degree_list())
    assert all(c > 0 for c in poly.coeffs()), (expr, poly)


def collocation():
    # Integrate the interpolation basis using the three polynomial moments.
    nodes = [(4-sqrt(6))/10, (4+sqrt(6))/10, R(1)]
    powers = Matrix([[1, c, expand(c*c)] for c in nodes])
    primitives = Matrix([[expand(c**k/k) for k in (1, 2, 3)] for c in nodes])
    A = (primitives * powers.inv(method="DM")).applyfunc(expand)
    b = A[2, :]
    assert b == Matrix([[(16-sqrt(6))/36, (16+sqrt(6))/36, R(1, 9)]])
    L = powers * Matrix([[1, -1, 1], [0, 2, -6], [0, 0, 6]])
    metric = diag(1, R(1, 3), R(1, 5))
    assert (L.T * diag(*b) * L).applyfunc(expand) == metric
    assert (b * L).applyfunc(expand) == Matrix([[1, 0, 0]])
    # The transformed collocation matrix is rational. Avoid symbolic inversion
    # of the three by three rational function over Q(sqrt(6)).
    B = (metric.inv() * L.T * diag(*b) * A * L).applyfunc(expand)
    assert (A * L - L * B).applyfunc(expand).is_zero_matrix
    z = symbols("z")
    row = ((b * L).applyfunc(expand) * ((eye(3)-z*B).inv() - eye(3))).applyfunc(cancel)
    denominator = 60 - 36*z + 9*z**2 - z**3
    numerator = (denominator * row).applyfunc(cancel)
    assert numerator == Matrix([[z**3-8*z**2+30*z, z**2-10*z, z**2]])
    print("Radau collocation, Legendre metric and rational residual row verified.")
    return z, numerator, denominator, metric


def common_maximum():
    z, num, den, metric = collocation()
    y, x, t = symbols("y x t", real=True)
    D = x**3+9*x*x+216*x+3600
    v, w = Matrix([30-x, -10, 0]), Matrix([-8, 1, 1])
    N = x*(v*v.T+x*w*w.T)
    rij = num.subs(z, I*y)
    assert expand(den.subs(z, I*y)*den.subs(z, -I*y)-D.subs(x, y*y)) == 0
    assert ((rij.conjugate().T * rij).applyfunc(lambda a: a.expand(complex=True).as_real_imag()[0])
            - N.subs(x, y*y)).applyfunc(expand).is_zero_matrix
    numerator = expand((metric.inv()*N).trace())
    assert numerator == x**3+12*x*x+1200*x
    quartic = x**4+656*x**3-864*x*x-28800*x-1440000
    assert expand(diff(numerator, x)*D - diff(D, x)*numerator + 3*quartic) == 0
    assert Poly(quartic, x).count_roots(0, oo) == 1
    lo, hi = R(1448, 100), R(1449, 100)
    assert quartic.subs(x, lo) < 0 < quartic.subs(x, hi)
    xb = (x, lo, hi)
    tb = (t, R(1), R(11, 10))
    E = N.diff(x)*D - N*D.diff(x)
    n = Matrix([0, 1, t])
    plane = Matrix([[1, 0], [0, -3*t], [0, 5]])
    assert (n.T * metric * plane).is_zero_matrix
    stationarity = (n.T*E*n)[0]
    a = 100*(2*x**3+9*x*x-3600)
    b = x*(7200+216*x-x**3)
    assert expand(stationarity - ((1+t)**2*b-a)) == 0
    for p in (b, a-4*b, 441*b-100*a):
        positive_on_box(p, xb)
    F = N - diag(D, 0, 0)
    H = plane.T*F*plane
    for p in ((n.T*F*n)[0], H[0, 0]-5000, H[1, 1]-12000,
              5000-H[0, 1], 5000+H[0, 1], H.det()):
        positive_on_box(p, xb, tb)
    assert 5000*12000 > 5000**2
    # Check the factorization for an arbitrary cubic after subtracting
    # its value and slope at the proposed double root.
    A, B, C, F0, r = symbols("A B C F0 r")
    poly = A*x**3+B*x*x+C*x+F0
    assert expand(poly-poly.subs(x, r)-(x-r)*poly.diff(x).subs(x, r)
                  -(x-r)**2*(A*x+B+2*A*r)) == 0
    # Both numerator and denominator increase. Bisect the stationary point
    # and enclose the quotient before taking the square root.
    for _ in range(75):
        mid = (lo+hi)/2
        if quartic.subs(x, mid) < 0:
            lo = mid
        else:
            hi = mid
    left = numerator.subs(x, lo)/D.subs(x, hi)
    right = numerator.subs(x, hi)/D.subs(x, lo)
    assert R("1.402836374836")**2 < left < right < R("1.402836374837")**2
    assert R("14.486960915844") < lo < hi < R("14.486960915845")
    print("Whole-box sign checks and unique positive stationary point verified.")
    print("14.486960915844 < x_* < 14.486960915845")
    print("1.402836374836 < C_* < 1.402836374837")


def real_support():
    # Independent indeterminates q=Q(t), u=Q(s). The projection is taken
    # for real s before analytic continuation.
    q, u, s, t = symbols("q u s t", real=True)
    H = u/(1-I*u)
    c = -I*(1-I*q)/(1+I*q)
    Ls = (I-H)/s
    U = (1-(u-q)**2/(1+u*u))/((1+q*q)*s)
    V = (1+(s+t)/(s-t)*(u-q)**2/(1+u*u))/((1+q*q)*s)
    # B_t=(t-z)/(t+z) attains the chosen projection. Its product
    # with h_s gives V, as a second derivation of the rational formula.
    assert cancel(c*c.conjugate()-1) == 0
    assert cancel(c*(I-2*q/(1-I*q))-1) == 0
    Ut = Vt = 1/((1+q*q)*t)
    assert cancel((2*t*Ut-(s+t)*U)/(s-t)-V) == 0
    assert cancel((c*Ls + (c*Ls).conjugate())/2-U) == 0
    assert cancel((2*t*Vt+(t-s)*V)/(t+s)-U) == 0
    z = symbols("z")
    assert cancel((t+z)/((t-z)*(s+z))-(2*t/(t-z)+(t-s)/(s+z))/(s+t)) == 0
    assert cancel((s+t)/(s-t)*(u-q)**2-(s*s-t*t)*((u-q)/(t-s))**2) == 0
    m0, m1, m2, y = symbols("m0 m1 m2 y", real=True)
    Y = m1-I*y*m0
    Q = t*m1+m2-I*y*(t*m0+m1)
    assert expand((Y*Q.conjugate()).as_real_imag()[1]+y*(m0*m2-m1*m1)) == 0
    assert expand(Y**2*(1+Q.conjugate()**2)-Y**2-(Y*Q.conjugate())**2) == 0
    print("Projected resolvent, boundary phase and moment identities verified.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O or PYTHONOPTIMIZE.")
    common_maximum()
    real_support()
