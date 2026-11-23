#!/usr/bin/env python3
"""Fixed-point interval arithmetic and independent Radau IIA tableau enclosure.

Intervals are fixed-point integers [lo, hi] / 2^K with outward rounding (floor for lo, ceil for hi), so every result
encloses the exact real result of the same operations on the enclosed reals.

Radau IIA nodes are taken from a DIFFERENT polynomial than the authors': the right-Radau points are the zeros of the
shifted-Legendre difference  P~_s(x) - P~_{s-1}(x)  (integer coefficients), isolated by exact sign changes on rational
brackets; the tableau is a_ij = int_0^{c_i} l_j(t) dt, evaluated in interval arithmetic.
"""
import sys
sys.dont_write_bytecode = True
from fractions import Fraction as Fr
from math import comb
import mpmath as mp

K = 520
ONE = 1 << K


def _fl(a, b):
    return a // b


def _ce(a, b):
    return -((-a) // b)


class R:
    """Enclosure [lo, hi]/2^K of a real number."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        if lo > hi:
            raise ValueError("empty interval")
        self.lo, self.hi = lo, hi

    @staticmethod
    def q(x):
        x = Fr(x)
        return R(_fl(x.numerator*ONE, x.denominator), _ce(x.numerator*ONE, x.denominator))

    @staticmethod
    def span(x, y):
        a, b = R.q(min(x, y)), R.q(max(x, y))
        return R(a.lo, b.hi)

    def _c(self, o):
        return o if isinstance(o, R) else R.q(o)

    def __add__(self, o):
        o = self._c(o)
        return R(self.lo + o.lo, self.hi + o.hi)
    __radd__ = __add__

    def __neg__(self):
        return R(-self.hi, -self.lo)

    def __sub__(self, o):
        o = self._c(o)
        return R(self.lo - o.hi, self.hi - o.lo)

    def __rsub__(self, o):
        return self._c(o) - self

    def __mul__(self, o):
        o = self._c(o)
        p = (self.lo*o.lo, self.lo*o.hi, self.hi*o.lo, self.hi*o.hi)
        return R(_fl(min(p), ONE), _ce(max(p), ONE))
    __rmul__ = __mul__

    def inv(self):
        if self.lo > 0:
            return R(_fl(ONE*ONE, self.hi), _ce(ONE*ONE, self.lo))
        if self.hi < 0:
            return R(_fl(ONE*ONE, self.hi), _ce(ONE*ONE, self.lo))
        raise ZeroDivisionError("interval contains 0")

    def __truediv__(self, o):
        return self*self._c(o).inv()

    def __rtruediv__(self, o):
        return self._c(o)*self.inv()

    def pos(self):
        return self.lo > 0

    def neg(self):
        return self.hi < 0

    def width(self):
        return Fr(self.hi - self.lo, ONE)

    def mid(self):
        return Fr(self.lo + self.hi, 2*ONE)

    def contains(self, x):
        x = Fr(x)
        return Fr(self.lo, ONE) <= x <= Fr(self.hi, ONE)

    def __float__(self):
        return float(self.mid())

    def __repr__(self):
        return f"[{float(Fr(self.lo, ONE)):.17g}, {float(Fr(self.hi, ONE)):.17g}]"


def ldl_pd(M, positive=lambda x: x.pos()):
    """Interval LDL^T using only the lower triangle; True => every symmetric matrix enclosed is positive definite."""
    n = len(M)
    L = [[None]*n for _ in range(n)]
    dg = [None]*n
    for j in range(n):
        a = M[j][j]
        for k in range(j):
            a = a - L[j][k]*L[j][k]*dg[k]
        if not positive(a):
            return False
        dg[j] = a
        for i in range(j + 1, n):
            a = M[i][j]
            for k in range(j):
                a = a - L[i][k]*L[j][k]*dg[k]
            L[i][j] = a/dg[j]
    return True


def ldl_pd_exact(M):
    n = len(M)
    L = [[None]*n for _ in range(n)]
    dg = [None]*n
    for j in range(n):
        a = M[j][j]
        for k in range(j):
            a -= L[j][k]*L[j][k]*dg[k]
        if not a > 0:
            return False
        dg[j] = a
        for i in range(j + 1, n):
            a = M[i][j]
            for k in range(j):
                a -= L[i][k]*L[j][k]*dg[k]
            L[i][j] = a/dg[j]
    return True


# ---------------------------------------------------------------- Radau IIA nodes and tableau

def shifted_legendre(n):
    """Integer coefficients (low to high) of P~_n(x) = P_n(2x - 1)."""
    return [(-1)**(n + k)*comb(n, k)*comb(n + k, k) for k in range(n + 1)]


def radau_right_poly(s):
    p, q = shifted_legendre(s), shifted_legendre(s - 1) + [0]
    return [a - b for a, b in zip(p, q)]


def peval(p, x):
    acc = 0
    for c in reversed(p):
        acc = acc*x + c
    return acc


def radau_nodes_float(s, dps=80):
    with mp.workdps(dps + 40):
        p = radau_right_poly(s)
        r = mp.polyroots(list(reversed(p)), maxsteps=500, extraprec=800)
        r = sorted(mp.re(x) for x in r)
    return r


def radau_node_brackets(s, halfwidth=Fr(1, 2**400)):
    p = radau_right_poly(s)
    assert peval(p, Fr(1)) == 0
    approx = radau_nodes_float(s, 150)
    out = []
    for x in approx[:-1]:
        with mp.workdps(200):
            xm = Fr(int(mp.nint(x*mp.mpf(2)**420)), 2**420)
        a, b = xm - halfwidth, xm + halfwidth
        assert peval(p, a)*peval(p, b) < 0
        out.append((a, b))
    for (a1, b1), (a2, b2) in zip(out, out[1:]):
        assert b1 < a2
    assert not out or (out[0][0] > 0 and out[-1][1] < 1)
    return out          # s-1 disjoint sign-change brackets + the exact root 1: exactly one root in each (degree s)


def lagrange_tableau(cs, one, zero):
    s = len(cs)
    A = [[None]*s for _ in range(s)]
    for j in range(s):
        poly, den = [one], one
        for k in range(s):
            if k == j:
                continue
            new = [zero]*(len(poly) + 1)
            for m, co in enumerate(poly):
                new[m] = new[m] - cs[k]*co
                new[m + 1] = new[m + 1] + co
            poly, den = new, den*(cs[j] - cs[k])
        for i in range(s):
            acc, pw = zero, cs[i]
            for m, co in enumerate(poly):
                acc = acc + co*pw/(m + 1)
                pw = pw*cs[i]
            A[i][j] = acc/den
    return A


LOB = {2: [[Fr(1, 2), Fr(-1, 2)], [Fr(1, 2), Fr(1, 2)]],
       3: [[Fr(1, 6), Fr(-1, 3), Fr(1, 6)], [Fr(1, 6), Fr(5, 12), Fr(-1, 12)], [Fr(1, 6), Fr(2, 3), Fr(1, 6)]]}


def tableau_exact(method, s):
    """Fractions when the tableau is rational, else None."""
    if method == "lobatto":
        return [r[:] for r in LOB[s]]
    if s == 1:
        return [[Fr(1)]]
    if s == 2:
        return lagrange_tableau([Fr(1, 3), Fr(1)], Fr(1), Fr(0))
    return None


def tableau_interval(method, s):
    E = tableau_exact(method, s)
    if E is not None:
        return [[R.q(x) for x in row] for row in E]
    cs = [R.span(a, b) for a, b in radau_node_brackets(s)] + [R.q(1)]
    return lagrange_tableau(cs, R.q(1), R.q(0))


def tableau_mp(method, s, dps=60):
    E = tableau_exact(method, s)
    with mp.workdps(dps):
        if E is not None:
            return mp.matrix([[mp.mpf(x.numerator)/x.denominator for x in row] for row in E])
        cs = radau_nodes_float(s, dps)
        cs[-1] = mp.mpf(1)
        # a different formula from the Lagrange integrals: A = Vhat V^{-1}, V_ik = c_i^(k-1), Vhat_ik = c_i^k / k
        V = mp.matrix(s, s)
        Vh = mp.matrix(s, s)
        for i in range(s):
            for k in range(s):
                V[i, k] = cs[i]**k
                Vh[i, k] = cs[i]**(k + 1)/(k + 1)
        return Vh*mp.inverse(V)

