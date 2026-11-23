#!/usr/bin/env python3
"""Exact / interval certificates for the dissipative run bound C_run <= C*(1 + pi^2/4).

Run from this directory: python3 dissipative_run.py

The algebra and inequalities use exact symbolic computations, Sturm counts and outward-rounded
intervals. K6 additionally illustrates the analytic logarithm identity at three numerical points.

K1  Radau IIA tableau: b = e3^T A, sum b = 1, b^T Pi^{-1} b = 1 (so the injection row has norm 1 at z = infinity).
K2  The factorisation used in Lemma 1:  h^2 mu b^T (I - h nu A)^{-1} A = (h mu / nu) b^T ((I - h nu A)^{-1} - I).
K3  Slow-mode multiplier on the axis: m(iy, A)^2 = y^2 (y^4 + 12 y^2 + 1200)/(y^6 + 9 y^4 + 216 y^2 + 3600).
K4  C*^2 <= c_up (rational) by an exact Sturm count, hence C* <= sqrt(c_up); and C*^2 > c_lo (tightness).
K5  Densities of mu_1 on the two half-axes and their difference (Lemma 3 (a)).
K6  |zeta - i|^2 - |zeta + i|^2 = 4B and the logarithmic inequality behind Lemma 3 (c).
K7  One mode: |d/dtau q(i e^tau)| = B exactly, so |dzeta/dtau| <= B by the triangle inequality (Lemma 3 (b)).
K8  The odd-part identity's integrand: pi m_o = -Im F(iy), F = q^2/(1+q^2) (Lemma 3 (a), exact rational check).
K9  Interval values: 1 + pi^2/4, C*(1 + pi^2/4) < 4.8642, 1 + 2(1 + pi^2/4) < 7.9349; and the old constants for comparison.
"""
from __future__ import annotations

import sys

import mpmath as mp
import sympy as sp

def say(*args):
    print(*args, flush=True)


def check(name, ok):
    say(f"[{'PASS' if ok else 'FAIL'}] {name}")
    if not ok:
        sys.exit(1)


s6 = sp.sqrt(6)
A = sp.Matrix([[(88 - 7 * s6) / 360, (296 - 169 * s6) / 1800, (-2 + 3 * s6) / 225],
               [(296 + 169 * s6) / 1800, (88 + 7 * s6) / 360, (-2 - 3 * s6) / 225],
               [(16 - s6) / 36, (16 + s6) / 36, sp.Rational(1, 9)]])
b = A[2, :]
I3 = sp.eye(3)

# ---------------------------------------------------------------- K1
check("K1 sum b = 1", sp.simplify(sum(b) - 1) == 0)
check("K1 b^T Pi^{-1} b = sum b_j = 1", sp.simplify(sum(b[j] ** 2 / b[j] for j in range(3)) - 1) == 0)
check("K1 b_j > 0", all(b[j].is_positive is True for j in range(3)))

# ---------------------------------------------------------------- K2
z = sp.symbols("z")          # z = h nu
Dz = (I3 - z * A)
lhs = (b * Dz.inv() * A) * z                      # h^2 mu b^T(I - h nu A)^{-1} A  times nu/(h mu), with z = h nu
rhs = b * (Dz.inv() - I3)
check("K2 z b^T (I - zA)^{-1} A = b^T((I - zA)^{-1} - I) (entrywise, exact rational functions of z)",
      all(sp.simplify(sp.together(lhs[j] - rhs[j])) == 0 for j in range(3)))

# ---------------------------------------------------------------- K3
# Exact route: with D(z) = det(I - zA) and adj = adjugate, b^T((I-zA)^{-1} - I) = (b^T adj(I - zA) - D b^T)/D, a row of
# polynomials of degree <= 3 in z over Q(sqrt6).  For z = iy, 3600|D(iy)|^2 = y^6 + 9y^4 + 216y^2 + 3600 and
# 3600 sum_j |num_j(iy)|^2/b_j is a polynomial of degree <= 6 in y; both sides of K3 are then compared as
# polynomials (coefficients exact in Q(sqrt6)).
y = sp.symbols("y", real=True)
M = I3 - z * A
Dpoly = sp.expand(M.det())
check("K3a det(I - zA) = 1 - 3z/5 + 3z^2/20 - z^3/60",
      sp.simplify(Dpoly - (1 - sp.Rational(3, 5) * z + sp.Rational(3, 20) * z ** 2 - z ** 3 / 60)) == 0)
num = [sp.expand(e) for e in (b * M.adjugate() - Dpoly * b)]
check("K3b numerator row has degree <= 3 in z", all(sp.Poly(e, z).degree() <= 3 for e in num))
numsq = 0
for j in range(3):
    e = sp.Poly(num[j], z)
    # e(iy) * conj(e(iy)) with real coefficients in Q(sqrt6): conj(e(iy)) = e(-iy)
    ey = sp.expand(e.as_expr().subs(z, sp.I * y))
    eyc = sp.expand(e.as_expr().subs(z, -sp.I * y))
    numsq += sp.expand(ey * eyc) / b[j]
numsq = sp.expand(sp.radsimp(sp.expand(3600 * numsq)))
Dsq = sp.expand(3600 * Dpoly.subs(z, sp.I * y) * Dpoly.subs(z, -sp.I * y))
check("K3c 3600|D(iy)|^2 = y^6 + 9y^4 + 216y^2 + 3600", sp.simplify(Dsq - (y ** 6 + 9 * y ** 4 + 216 * y ** 2 + 3600)) == 0)
check("K3d 3600 sum_j |num_j(iy)|^2/b_j = y^2(y^4 + 12y^2 + 1200), so m(iy,A)^2 = y^2(y^4+12y^2+1200)/(y^6+9y^4+216y^2+3600)",
      sp.simplify(numsq - y ** 2 * (y ** 4 + 12 * y ** 2 + 1200)) == 0)

# ---------------------------------------------------------------- K4
t = sp.symbols("t")
cstar_f = mp.mpf("1.4028363748363382")
c_up = sp.Rational(19679505, 10000000)   # 1.9679505 > C*^2 = 1.96794989...
c_lo = sp.Rational(19679490, 10000000)
for c, name, want_root in ((c_up, "c_up", False), (c_lo, "c_lo", True)):
    P = sp.Poly(sp.expand(c * (t ** 3 + 9 * t ** 2 + 216 * t + 3600) - t * (t ** 2 + 12 * t + 1200)), t)
    nroots = P.count_roots(0, sp.oo)          # exact (Sturm) count of roots in [0, oo)
    pos0 = P.eval(0) > 0
    if want_root:
        witness = P.eval(sp.Rational(29, 2))
        check(f"K4 {name} = {c}: P_c(29/2) = -18533/8000000 < 0 (so C*^2 > {name})",
              witness == -sp.Rational(18533, 8000000) and witness < 0)
    else:
        check(f"K4 {name} = {c}: P_c(0) > 0, no root in [0, oo), so m(iy,A)^2 < {name} for all y", pos0 and nroots == 0)
say(f"     hence C* <= sqrt({c_up}) = {mp.sqrt(mp.mpf(19679505) / 10 ** 7)}; float C* = {cstar_f}")

# the defining quartic of C*^2 (paper): 39204c^4 - 59049c^3 + 401328c^2 - 1352800c + 970000; root between c_lo, c_up
cc = sp.symbols("c")
quart = sp.Poly(39204 * cc ** 4 - 59049 * cc ** 3 + 401328 * cc ** 2 - 1352800 * cc + 970000, cc)
check("K4 the quartic of C*^2 has exactly one root in (c_lo, c_up)", quart.count_roots(c_lo, c_up) == 1)

# ---------------------------------------------------------------- K5
Ar, Br = sp.symbols("A B", positive=True)
zeta = Ar - sp.I * Br
Hp = zeta / (1 - sp.I * zeta)                     # H(iy) at mu = i, y > 0
Hm = sp.conjugate(zeta) / (1 - sp.I * sp.conjugate(zeta))   # H(-iy)
re_p = sp.simplify(sp.re(sp.expand_complex(Hp)))
re_m = sp.simplify(sp.re(sp.expand_complex(Hm)))
check("K5 pi m(y)  = Re H(iy)  = A/(A^2 + (1-B)^2) = A/|zeta+i|^2", sp.simplify(re_p - Ar / (Ar ** 2 + (1 - Br) ** 2)) == 0)
check("K5 pi m(-y) = Re H(-iy) = A/(A^2 + (1+B)^2) = A/|zeta-i|^2", sp.simplify(re_m - Ar / (Ar ** 2 + (1 + Br) ** 2)) == 0)
diff = sp.simplify(re_p - re_m - 4 * Ar * Br / ((Ar ** 2 + (1 - Br) ** 2) * (Ar ** 2 + (1 + Br) ** 2)))
check("K5 pi(m(y) - m(-y)) = 4AB/(|zeta+i|^2 |zeta-i|^2) >= 0", diff == 0)
# Im of 1/(1 - i conj(zeta)) equals pi m(-y)  (p = m(-.) is Im of Phi(-iy))
Phit = 1 / (1 - sp.I * sp.conjugate(zeta))
check("K5 pi m(-y) = Im Phi(-iy), Phi = 1/(1 - i q)", sp.simplify(sp.im(sp.expand_complex(Phit)) - re_m) == 0)
check("K5 |Phi'| factor: |1 - i conj(zeta)|^2 = (1+B)^2 + A^2 = |zeta - i|^2",
      sp.simplify(sp.expand(sp.Abs(1 - sp.I * sp.conjugate(zeta)) ** 2 - ((1 + Br) ** 2 + Ar ** 2))) == 0)

# ---------------------------------------------------------------- K6
X = Ar ** 2 + (1 + Br) ** 2            # |zeta - i|^2
Y = Ar ** 2 + (1 - Br) ** 2            # |zeta + i|^2
check("K6 |zeta-i|^2 - |zeta+i|^2 = 4B", sp.simplify(X - Y - 4 * Br) == 0)
check("K6 |zeta-i|^2 >= 1 + |zeta|^2 (B >= 0)", sp.simplify(X - (1 + Ar ** 2 + Br ** 2) - 2 * Br) == 0)
# -Im arctan(zeta) = (1/4) ln(X/Y): verify at a few exact rational points to 50 digits (identity of elementary fns)
mp.mp.dps = 50
ok = True
for (a_, b_) in ((mp.mpf(1) / 3, mp.mpf(2)), (mp.mpf(5), mp.mpf(1) / 7), (mp.mpf("0.01"), mp.mpf("0.99"))):
    zz = mp.mpc(a_, -b_)
    lhs_ = -mp.im(mp.atan(zz))
    rhs_ = mp.log((a_ ** 2 + (1 + b_) ** 2) / (a_ ** 2 + (1 - b_) ** 2)) / 4
    ok &= abs(lhs_ - rhs_) < mp.mpf(10) ** -45
check("K6 -Im arctan(A - iB) = (1/4) ln(|zeta-i|^2/|zeta+i|^2) (principal branch, 3 points, 50 digits)", ok)
say("     and (1/4) ln(X/Y) >= (X - Y)/(4X) = B/|zeta - i|^2 because ln u >= 1 - 1/u for u = X/Y >= 1.")

# ---------------------------------------------------------------- K7
w_, g_, yy = sp.symbols("w gamma y", positive=True)
term = w_ / (g_ + sp.I * yy)                       # one mode of q(iy)
dterm = yy * sp.diff(term, yy)                     # d/dtau with tau = ln y
mod2 = sp.simplify(sp.expand(dterm * sp.conjugate(dterm)))
Bterm = w_ * yy / (g_ ** 2 + yy ** 2)
check("K7 one mode: |d/dtau [w/(gamma + i y)]|^2 = (w y/(gamma^2+y^2))^2 = B_l^2", sp.simplify(mod2 - Bterm ** 2) == 0)
check("K7 one mode: -Im w/(gamma + iy) = w y/(gamma^2 + y^2) = B_l > 0",
      sp.simplify(-sp.im(sp.expand_complex(term)) - Bterm) == 0)

# ---------------------------------------------------------------- K8
F = zeta ** 2 / (1 + zeta ** 2)
mo = 2 * Ar * Br / ((Ar ** 2 + (1 - Br) ** 2) * (Ar ** 2 + (1 + Br) ** 2))   # pi m_o = pi (m(y) - m(-y))/2
check("K8 pi m_o = -Im F(zeta), F = q^2/(1+q^2), zeta = q(iy)", sp.simplify(-sp.im(sp.expand_complex(F)) - mo) == 0)

# ---------------------------------------------------------------- K9
iv = mp.iv
iv.dps = 40
pi = iv.pi
beta_max = 1 + pi ** 2 / 4
cstar_up = iv.sqrt(iv.mpf(19679505) / 10 ** 7)
run = cstar_up * beta_max
mem = 1 + 2 * beta_max
say(f"     1 + pi^2/4 in {beta_max}")
say(f"     sqrt(c_up)(1 + pi^2/4) in {run}")
check("K9 C*(1 + pi^2/4) < 4.8642", run.b < mp.mpf("4.8642"))
check("K9 1 + 2(1 + pi^2/4) < 7.9349 (memory-perturbation constant)", mem.b < mp.mpf("7.9349"))
old_C0 = iv.mpf("42.753404")
old_split = iv.mpf("1.925513") + 2 * iv.mpf("0.995809") / iv.mpf("0.6601704")
say(f"     comparison: old C_0 = 42.753404 -> new {beta_max}; old split factor {old_split}")
say(f"     old route (split over kappa_j) with the new C_0: {old_split * beta_max}  (< 17.14)")
check("K9 old split factor x (1 + pi^2/4) < 17.14", (old_split * beta_max).b < mp.mpf("17.14"))

say("all certificates passed")
