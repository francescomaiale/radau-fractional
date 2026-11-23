#!/usr/bin/env python3
"""Exact (symbolic) steps of the dissipative extension of the physical-stage bounds.

Polynomial identities and coefficient signs use SymPy over Q(sqrt(6)).
Decimal displays of roots and extrema are approximations.

  C1  tableau, algebraic stability, stage polynomials D, N_i
  C2  quadrature identity  ||Pi^{-1/2} g(A)^T b|| = ||Pi^{1/2} g(A) 1||  for every g(A)
  C3  slow-mode endpoint function on the imaginary axis, its maximum C* (closed form)
  C4  shift identity and the representation  alpha I + beta (A^{-1}+tau I)^{-1}
        = ((a A + c I)^{-1} + d I)^{-1}
  C5  chord step: kappa_max identity and the polynomial certificate N(zeta) <= C*
  C6  the same certificate for the endpoint delta-term constant  sup |1 - R(iy)|
  C7  matrix version for the full-stage constant (principal minors)
Run from this directory: python3 dissipative_step.py
"""
import sys
import sympy as sp
import mpmath

if not __debug__:
    raise RuntimeError("Run the proof checks with Python assertions enabled.")


def say(*args):
    line = ' '.join(str(a) for a in args)
    print(line, flush=True)
    if any(isinstance(a, (bool, type(sp.false))) and not a for a in args):
        raise ArithmeticError(line)


mpmath.mp.dps = 40
s6 = sp.sqrt(6)
A = sp.Matrix([[(88 - 7 * s6) / 360, (296 - 169 * s6) / 1800, (-2 + 3 * s6) / 225],
               [(296 + 169 * s6) / 1800, (88 + 7 * s6) / 360, (-2 - 3 * s6) / 225],
               [(16 - s6) / 36, (16 + s6) / 36, sp.Rational(1, 9)]])
b = A.row(2).T
Pi = sp.diag(*b)
one = sp.ones(3, 1)
I3 = sp.eye(3)
z = sp.symbols('z')
x, y, u, c, s = sp.symbols('x y u c s', real=True)


def absq(expr):
    """|expr|^2 for an expression in the real symbols x, y (and I)."""
    e = sp.expand(expr)
    return sp.expand(sp.re(e) ** 2 + sp.im(e) ** 2)


def nonneg_coeffs_in_y(poly_expr, cval):
    """True if poly_expr(y) has only nonnegative coefficients after c := cval (exact)."""
    p = sp.Poly(sp.expand(poly_expr.subs(c, cval)), y)
    return all(sp.nsimplify(co) >= 0 for co in p.all_coeffs())


# ---------------------------------------------------------------- C1
say('C1  Radau IIA (3 stages): exact tableau over Q(sqrt 6)')
M_alg = sp.simplify(Pi * A + A.T * Pi - b * b.T)
v = sp.Matrix([(s6 - 1) / 2, -(s6 + 1) / 2, 1])
say('    Pi A + A^T Pi - b b^T - v v^T/81 == 0 :', sp.simplify(M_alg - v * v.T / 81) == sp.zeros(3, 3))
say('    stiffly accurate (e3^T A = b^T)       :', sp.simplify(A.row(2) - b.T) == sp.zeros(1, 3))
Mz = I3 - z * A
D = sp.expand(sp.simplify(Mz.det()))
adj1 = Mz.adjugate() * one
Nst = [sp.expand(sp.simplify(adj1[i])) for i in range(3)]
say('    D(z)   = det(I - zA)          =', D)
for i in range(3):
    say('    N_%d(z) = [adj(I - zA) 1]_%d =' % (i + 1, i + 1), Nst[i])
say('    R(z) = N_3/D (stability function, [2/3] Pade)')

# ---------------------------------------------------------------- C2
say('\nC2  Quadrature identity (uses B(5), C(2), D(2) of Radau IIA)')
ok = True
for j in range(3):
    for k in range(3):
        g1 = sp.simplify((one.T * (A.T) ** j * Pi * A ** k * one)[0])
        g2 = sp.simplify((b.T * A ** j * Pi.inv() * (A ** k).T * b)[0])
        ok &= sp.simplify(g1 - g2) == 0
        ok &= sp.simplify(g1 - sp.Rational(1, sp.factorial(j) * sp.factorial(k) * (j + k + 1))) == 0
say('    1^T (A^T)^j Pi A^k 1 = b^T A^j Pi^{-1} (A^k)^T b = 1/(j! k! (j+k+1)),  j,k=0,1,2 :', ok)
say('    => ||Pi^{-1/2} g(A)^T b||_2 = ||Pi^{1/2} g(A) 1||_2 for every complex g(A) in span{I,A,A^2}')

# ---------------------------------------------------------------- C3
say('\nC3  Slow-mode endpoint function m(iy,A)^2 = ||Pi^{-1/2}((I-iyA)^{-1}-I)^T b||^2, row (b^T) form')
# row form:  b^T (adj(I-zA) - D I) / D  , weighted by Pi^{-1}
adjM = Mz.adjugate()
row = (b.T * (adjM - D * I3)).applyfunc(lambda e: sp.expand(e.subs(z, sp.I * y)))
num_axis = sp.expand(sum(absq(row[i]) / b[i] for i in range(3)))
num_axis = sp.nsimplify(sp.simplify(num_axis))
den_axis = absq(D.subs(z, sp.I * y))
m2 = sp.factor(sp.simplify(num_axis / den_axis))
say('    m(iy,A)^2 =', m2)
m2s = sp.factor(m2.subs(y, sp.sqrt(s)))
say('    with s = y^2:  m^2 =', m2s)
nu, de = sp.fraction(sp.together(m2s))
crit = sp.factor(sp.expand(sp.diff(nu, s) * de - nu * sp.diff(de, s)))
say('    d/ds m^2 = 0  <=>', crit, ' = 0')
critp = sp.Poly(sp.factor_list(crit)[1][-1][0], s)
say('    critical quartic irreducible over Q:', critp.is_irreducible,
    '; real roots:', [sp.N(r, 20) for r in sp.real_roots(critp)])
sstar = [r for r in sp.real_roots(critp) if r > 0]
assert len(sstar) == 1
sstar = sstar[0]
Cstar2 = m2s.subs(s, sstar)
cc = sp.symbols('cc')
res = sp.factor(sp.resultant(sp.expand(nu - cc * de), critp.as_expr(), s))
quart = sp.Poly(sp.factor_list(res)[1][-1][0], cc)
say('    C*^2 is a root of', quart.as_expr(), '(irreducible:', quart.is_irreducible, ')')
say('    real roots of that quartic:', [sp.N(r, 25) for r in sp.real_roots(quart)])
Cs2_num = sp.N(Cstar2, 40)
say('    s*  =', sp.N(sstar, 30), '   y* = sqrt(s*) =', sp.N(sp.sqrt(sstar), 30))
say('    C*^2 =', Cs2_num)
say('    C*   =', sp.N(sp.sqrt(Cstar2), 30))
say('    m^2 - 1 =', sp.factor(sp.simplify(m2s - 1)), '  (> 0 iff s > sqrt(28096) - 164 = %.6f, |y| > %.6f)'
    % (28096 ** 0.5 - 164, (28096 ** 0.5 - 164) ** 0.5))
say('    limits: m^2 -> 0 (s->0), m^2 -> 1 (s->oo); unique interior critical point => maximum at s*')

# ---------------------------------------------------------------- C4
say('\nC4  Shift identity and representation of the cone')
say('    All matrices involved are functions of the diagonalisable A (distinct eigenvalues), so the')
say('    matrix identities hold iff the scalar identities hold at every eigenvalue; checked symbolically.')
sig, dd, zz = sp.symbols('sigma d zz')            # sigma: eigenvalue of S
sd = 1 / (1 / sig + dd)                            # eigenvalue of (S^-1 + dI)^-1
g = lambda zv, sv: 1 / (1 - zv * sv) - 1
say('    G_{(S^-1+dI)^-1}(z) == z/(z-d) G_S(z-d)  (scalar form):',
    sp.simplify(g(zz, sd) - zz / (zz - dd) * g(zz - dd, sig)) == 0)
al, be, ta, kp = sp.symbols('alpha beta t0 kappa', positive=True)   # ta = t0 (rate); kp: eigenvalue of A^{-1}
a_ = (be + al * ta) ** 2 / be
c_ = al * (be + al * ta) / be
d_ = ta / (be + al * ta)
lhs = al + be / (kp + ta)                          # alpha I + beta (A^-1 + tau I)^-1
rhs = 1 / (1 / (a_ / kp + c_) + d_)                # ((aA + cI)^-1 + dI)^-1
say('    alpha I + beta (A^-1+t0 I)^-1 == ((aA+cI)^-1 + dI)^-1 with')
say('      a=(beta+alpha t0)^2/beta, c=alpha(beta+alpha t0)/beta, d=t0/(beta+alpha t0):',
    sp.simplify(lhs - rhs) == 0)

# ---------------------------------------------------------------- C5
say('\nC5  Chord step for S = A + kappa I')
zp = sp.symbols('zp')
xr, yr = sp.symbols('xr yr', real=True)
zpv = xr + sp.I * yr
kmax = -sp.re(1 / zpv)
ub = sp.simplify(1 + kmax * zpv)
vt_z = (zpv / sp.conjugate(zpv) - 1) / 2
say('    1 + kappa_max z\' == -vartheta(z\'),  kappa_max = -Re(1/z\'), vartheta(zeta) = (zeta/conj(zeta) - 1)/2 :',
    sp.simplify(sp.expand_complex(ub + vt_z)) == 0)
# N(zeta)^2 = ||Pi^{-1/2}(D I + vartheta adj)^T b||^2/|D|^2 ;  vartheta = i y/conj(zeta)  (zeta = x + i y)
zeta = x + sp.I * y
zb = x - sp.I * y
rowc = (b.T * (zb * D.subs(z, zeta) * I3 + sp.I * y * adjM.subs(z, zeta)))
Num_row = sp.expand(sum(absq(rowc[i]) / b[i] for i in range(3)))
Num_row = sp.expand(sp.nsimplify(sp.simplify(Num_row)))
Num_col = sp.expand(sum(b[i] * absq(zb * D.subs(z, zeta) + sp.I * y * Nst[i].subs(z, zeta)) for i in range(3)))
Num_col = sp.expand(sp.nsimplify(sp.simplify(Num_col)))
Den = sp.expand((x ** 2 + y ** 2) * absq(D.subs(z, zeta)))
say('    numerator from the b^T (endpoint) form == numerator from the 1 (stage) form:',
    sp.simplify(Num_row - Num_col) == 0, '; sqrt(6) cancels:', not Num_row.has(s6))
say('    N(x+iy)^2 = Num/Den with')
say('      3600 Num =', sp.expand(3600 * Num_row))
say('      3600 Den =', sp.factor(3600 * Den))
say('    on x = 0: N(iy)^2 == m(iy,A)^2 :', sp.simplify(Num_row.subs(x, 0) / Den.subs(x, 0) - m2) == 0)
P = sp.expand((c * Den - Num_row).subs(x, -u))
Pu = sp.Poly(P, u)
coeffs = list(reversed(Pu.all_coeffs()))
say('    P(u,y) = c Den - Num at x = -u <= 0, coefficients of u^k:')
for k, co in enumerate(coeffs):
    say('      u^%d:' % k, sp.factor(co))
# u^0 coefficient equals y^2 Den_axis(y) (c - m^2)/3600 with Den_axis = |D(iy)|^2 * 3600
u0_check = sp.simplify(coeffs[0] - y ** 2 * den_axis * (c - m2))
say('    u^0 coefficient == y^2 |D(iy)|^2 (c - m(iy,A)^2):', u0_check == 0)
thr = sp.Rational(19, 12)
okpos = all(nonneg_coeffs_in_y(co, thr) for co in coeffs[1:])
say('    for c = 19/12 every u^k (k>=1) coefficient has only nonnegative coefficients in y:', okpos)
say('    (each u^k coefficient, k>=1, is affine in c with positive slope coefficientwise, so this persists for c >= 19/12)')
slopes_ok = all(all(sp.nsimplify(cf) >= 0 for cf in sp.Poly(sp.expand(sp.diff(co, c)), y).all_coeffs())
                for co in coeffs[1:])
say('    slopes d/dc of all u^k (k>=1) coefficients have nonnegative y-coefficients:', slopes_ok)
say('    m(iy,A)^2 at y^2=14 exceeds 19/12:', m2s.subs(s, 14) > thr)
say('    => for c = C*^2: P(u,y) >= 0 on u >= 0, y >= 0, i.e. N <= C* on the closed second quadrant;')
say('       N(conj zeta) = N(zeta) covers the third quadrant.')

# ---------------------------------------------------------------- C6
say('\nC6  Endpoint delta-term constant  sup |e3^T((I - zS)^{-1} - I) 1|')
r_axis = sp.factor(sp.simplify(absq(D.subs(z, sp.I * y) - Nst[2].subs(z, sp.I * y)) / den_axis))
say('    |1 - R(iy)|^2 =', r_axis)
r_s = sp.factor(r_axis.subs(y, sp.sqrt(s)))
nu2, de2 = sp.fraction(sp.together(r_s))
crit2 = sp.Poly(sp.factor_list(sp.expand(sp.diff(nu2, s) * de2 - nu2 * sp.diff(de2, s)))[1][-1][0], s)
say('    critical polynomial:', crit2.as_expr(), ' irreducible:', crit2.is_irreducible)
pos = [r for r in sp.real_roots(crit2) if r > 0]
vals = [(sp.N(r, 25), sp.N(sp.sqrt(r_s.subs(s, r)), 25)) for r in pos]
say('    positive critical points (s, |1-R|):', vals)
res2 = sp.factor(sp.resultant(sp.expand(nu2 - cc * de2), crit2.as_expr(), s))
say('    c_dend^2 is a root of', sp.factor_list(res2)[1][-1][0])
cd2 = max(sp.N(r_s.subs(s, r), 40) for r in pos)
say('    c_dend = sup_y |1 - R(iy)| =', sp.N(sp.sqrt(cd2), 25))
Num2 = sp.expand(absq(zb * D.subs(z, zeta) + sp.I * y * Nst[2].subs(z, zeta)))
P2 = sp.Poly(sp.expand((c * Den - Num2).subs(x, -u)), u)
co2 = list(reversed(P2.all_coeffs()))
for k, co in enumerate(co2):
    say('      u^%d:' % k, sp.factor(co))
thr2 = sp.Rational(73, 36)
say('    for c = 73/36 all u^k (k>=1) coefficients nonnegative in y:',
    all(nonneg_coeffs_in_y(co, thr2) for co in co2[1:]),
    '; slopes nonnegative:', all(all(sp.nsimplify(cf) >= 0 for cf in sp.Poly(sp.expand(sp.diff(co, c)), y).all_coeffs())
                                  for co in co2[1:]))
say('    |1-R(iy)|^2 at y^2=8 exceeds 73/36:', r_s.subs(s, 8) > thr2)
say('    u^0 == y^2 |D(iy)|^2 (c - |1-R(iy)|^2):', sp.simplify(co2[0] - y ** 2 * den_axis * (c - r_axis)) == 0)

# ---------------------------------------------------------------- C7
say('\nC7  Full-stage constant c_A = sup ||Pi^{1/2} A G_S(z) Pi^{-1/2}||_2 over the cone')
say('    Chord-boundary function N_A(zeta) = ||Pi^{1/2} A (I + vartheta R_A(zeta)) Pi^{-1/2}||, vartheta = i Im zeta/conj(zeta).')
say('    N_A <= sqrt(c)  <=>  P := c (x^2+y^2)|D|^2 Pi - W^* Pi W >= 0,  W = A (conj(zeta) D I + i y adj(I - zeta A)).')
say('    P >= 0 iff all 7 principal minors are >= 0.  With x = -u and c = c0 + delta, every u^k coefficient (k >= 1) of every')
say('    minor is checked to have nonnegative coefficients as a polynomial in (y, delta); the u^0 coefficients are the minors')
say('    of P(0, y), which are >= 0 for c = c_A^2 by the definition of c_A (sup over the imaginary axis).')


def sign_q6(e):
    """Exact sign of a + b sqrt(6), a, b rational: returns -1, 0, 1."""
    e = sp.expand(e)
    pe = sp.Poly(e, s6) if e.has(s6) else None
    a_ = sp.Rational(e) if pe is None else sp.Rational(pe.coeff_monomial(1))
    b_ = sp.Rational(0) if pe is None else sp.Rational(pe.coeff_monomial(s6))
    if a_ == 0 and b_ == 0:
        return 0
    if a_ >= 0 and b_ >= 0:
        return 1
    if a_ <= 0 and b_ <= 0:
        return -1
    if a_ > 0:                      # b < 0
        return 1 if a_ ** 2 > 6 * b_ ** 2 else (-1 if a_ ** 2 < 6 * b_ ** 2 else 0)
    return 1 if 6 * b_ ** 2 > a_ ** 2 else (-1 if 6 * b_ ** 2 < a_ ** 2 else 0)


dl = sp.symbols('delta', real=True)
Wm = (A * (zb * D.subs(z, zeta) * I3 + sp.I * y * adjM.subs(z, zeta))).applyfunc(sp.expand)
Dz = sp.expand(D.subs(z, zeta))
Dabs2 = sp.expand(sp.re(Dz) ** 2 + sp.im(Dz) ** 2)
Gm = (Wm.H * Pi * Wm).applyfunc(sp.expand)
Pm = (c * (x ** 2 + y ** 2) * Dabs2 * Pi - Gm).applyfunc(sp.expand)
c0 = sp.Rational(6436, 10000)
mins = [('(%d)' % i, Pm[i, i]) for i in range(3)]
mins += [('(%d,%d)' % (i, j), Pm[i, i] * Pm[j, j] - Pm[i, j] * Pm[j, i]) for (i, j) in [(0, 1), (0, 2), (1, 2)]]
mins.append(('det', Pm.det(method='berkowitz')))
all_ok = True
count = 0
for name, mm in mins:
    mm = sp.expand(mm)
    assert sp.expand(sp.im(mm)) == 0
    pu7 = sp.Poly(sp.expand(sp.re(mm).subs({x: -u, c: c0 + dl})), u)
    ok = True
    nco = 0
    for k, co in enumerate(reversed(pu7.all_coeffs())):
        if k == 0:
            continue
        for cf in sp.Poly(sp.expand(co), y, dl).coeffs():
            nco += 1
            if sign_q6(cf) < 0:
                ok = False
    count += nco
    all_ok &= ok
    say('    minor %-6s: u-degree %2d, %5d coefficients (k >= 1) in (y, delta), all nonnegative: %s' % (name, pu7.degree(), nco, ok))
y0 = sp.Rational(22, 5)
Pa = Pm.subs({x: 0, y: y0, c: c0})
neg = [sign_q6(sp.re(sp.expand(Pa.det(method='berkowitz'))))]
say('    c_A^2 > c0 = 0.6436: det P(0, 22/5) at c = c0 has sign %d (negative, so P(0,22/5) is not PSD there)' % neg[0])
say('    => for c = c_A^2 >= c0: P(-u, y) >= 0 on u, y >= 0; N_A <= c_A on the closed left half-plane; with Lemma 3 and the')
say('       kappa-convexity the full-stage constant over the cone equals its slow-mode value:', all_ok and neg[0] < 0)

assert all_ok and count == 1314 and neg[0] < 0
print("Verified the stage bound with 1314 exact coefficient signs.")
