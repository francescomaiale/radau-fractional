#!/usr/bin/env python3
"""Exact certificates for the propagation constants of the validated trajectory bound (Lemma A.17), three-stage
Radau IIA, over Q(sqrt 6), for x >= 0. With D(x) = det(I + xA) and adj = adj(I + xA):

  C1  phi(x) := R(-x) = e3^T (I + xA)^{-1} 1 lies in (0, 1]   [N = e3^T adj 1 > 0, D - N >= 0]
  C4  g_e(x) = ||Pi^{-1/2} (e3^T (I + xA)^{-1} A)^T||_2 <= 1  and  x g_e(x) <= 3 = b_3^{-1/2}
                                                        [D^2 - sum v_i^2/b_i >= 0, 9 D^2 - x^2 sum v_i^2/b_i >= 0]
  C5  D(x) > 0.
  CA  rho phi(rho x) - phi(x) <= rho - 1               for rho = 1 + s, s >= 0, x >= 0
  CB  phi(x) - (2 - rho) phi(rho x) <= rho - 1         for rho = 1 + s, s >= 0, x >= 0
      (CA and CB make the two half-planes of Lemma A.17 invariant; they give K_xi = 1.) Cleared of the
      denominators D(x) D(rho x) > 0, each is s x times a polynomial in (x, s) with nonnegative coefficients.
  Not true, and not used: e3^T (I + xA)^{-1} A >= 0 entrywise (its first entry changes sign at x = 5 sqrt(6)/3).

A polynomial is certified nonnegative on [0, oo) either because all its coefficients are nonnegative, or, failing
that, because it is positive at 0 and its norm polynomial Q conj(Q) (rational coefficients) has no root in (0, oo)
(exact real-root isolation). Anything else stops the script. Prints every polynomial.

  python3 memory_propagation.py
"""
import sympy as sp

x = sp.symbols("x", nonnegative=True)
s6 = sp.sqrt(6)
A = sp.Matrix([[(88 - 7*s6)/360, (296 - 169*s6)/1800, (-2 + 3*s6)/225],
               [(296 + 169*s6)/1800, (88 + 7*s6)/360, (-2 - 3*s6)/225],
               [(16 - s6)/36, (16 + s6)/36, sp.Rational(1, 9)]])
b = [A[2, j] for j in range(3)]
one = sp.Matrix([1, 1, 1])
e3 = sp.Matrix([[0, 0, 1]])
M = sp.eye(3) + x * A
D = sp.expand(M.det(method="berkowitz"))
adj = M.adjugate(method="berkowitz").applyfunc(sp.expand)


def clean(p):
    return sp.Poly(sp.expand(sp.radsimp(sp.expand(p))), x)


def nonneg(name, p):
    """Certify p(x) >= 0 on [0, oo); p exact over Q(sqrt 6). Returns True or raises."""
    P = clean(p)
    co = [sp.nsimplify(sp.radsimp(c)) for c in P.all_coeffs()]
    if all(c.is_nonnegative is True for c in co):
        how = "all coefficients >= 0"
    else:
        # exact: positive at 0 (or zero with positive leading behaviour) and no root in (0, oo)
        Q = P
        while sp.simplify(Q.eval(0)) == 0:      # divide out x^k
            Q = sp.Poly(sp.cancel(Q.as_expr() / x), x)
        # Sturm count needs a polynomial over a field; Q(sqrt 6) coefficients: use the norm polynomial
        # Q * conj(Q), which has rational coefficients and the same real roots plus those of the conjugate.
        conj = sp.Poly(Q.as_expr().subs(s6, -s6), x)
        Nq = sp.Poly(sp.expand(Q.as_expr() * conj.as_expr()), x)
        Nq = sp.Poly(sp.nsimplify(Nq.as_expr()), x, domain="QQ")
        roots = len([r for r in sp.real_roots(Nq) if r > 0])               # exact real-root isolation
        q0 = Q.eval(0)
        if q0.is_positive is True and roots == 0:
            how = f"value at 0 positive ({float(q0):.6g}) and no root in (0, oo) (norm polynomial, exact)"
        else:
            raise SystemExit(f"{name}: not certified by the exact routes (coefficients, or norm-polynomial roots)")
    print(f"  {name}: {how}")
    print(f"      = {sp.nsimplify(P.as_expr())}")
    return True


print("D(x) =", sp.nsimplify(clean(D).as_expr()))
nonneg("C5  D", D)

N = (e3 * adj * one)[0]
print("C1  R(-x) = N/D,  N =", sp.nsimplify(clean(N).as_expr()))
nonneg("C1a N", N)
nonneg("C1b D - N", D - N)

v = e3 * adj * A
Sv = sum(sp.expand(v[i]**2) * sp.radsimp(1 / b[i]) for i in range(3))
nonneg("C4a D^2 - sum v_i^2/b_i   (g_e <= 1)", D**2 - Sv)
nonneg("C4b 9 D^2 - x^2 sum v_i^2/b_i   (x g_e <= 3)", 9 * D**2 - x**2 * Sv)
print("g_e(0) =", sp.nsimplify(sp.sqrt(sp.radsimp(Sv.subs(x, 0))) / D.subs(x, 0)),
      "; lim x g_e(x) =", sp.nsimplify(sp.limit(x * sp.sqrt(Sv) / D, x, sp.oo)))

# CA, CB: two variables. N and D are rational (Radau IIA's stability function), so this is exact over Q.
s_, x_ = sp.symbols("s x_", nonnegative=True)
Nq = sp.Poly(sp.nsimplify(clean(N).as_expr()), x).as_expr()
Dq = sp.Poly(sp.nsimplify(clean(D).as_expr()), x).as_expr()
Nf = lambda z: Nq.subs(x, z)
Df = lambda z: Dq.subs(x, z)
r = 1 + s_
for name, Q in (("CA", s_ * Df(x_) * Df(r * x_) - r * Nf(r * x_) * Df(x_) + Nf(x_) * Df(r * x_)),
                ("CB", s_ * Df(x_) * Df(r * x_) - Nf(x_) * Df(r * x_) + (1 - s_) * Nf(r * x_) * Df(x_))):
    Q = sp.expand(Q)
    q, rem = sp.div(Q, s_ * x_, s_, x_)
    assert rem == 0, name
    P = sp.Poly(q, x_, s_)
    neg = [c for c in P.coeffs() if c < 0]
    if neg:
        raise SystemExit(f"{name}: NOT certified, negative coefficients {neg}")
    print(f"  {name}: (s x) * polynomial with {len(P.coeffs())} terms, all coefficients >= 0")
    print(f"      = s x ({sp.factor(q)})")
print("ALL CERTIFIED")
