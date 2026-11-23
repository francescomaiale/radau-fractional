"""Verify the three-stage Radau IIA endpoint factor in Proposition 3.11."""
import json
from fractions import Fraction
from pathlib import Path

import mpmath as mp
import numpy as np

from ivr import ONE, R, ldl_pd, tableau_interval, tableau_mp
from monotone_matrix import Lprime

if not __debug__:
    raise RuntimeError("Run this certificate without Python optimization (-O).")

root = Path(__file__).resolve().parent / "certificates"
th = Fraction(1, 1 + 10**12)
s = 3
lo, hi, exact_upper = "1.4457649", "1.445765", "1.445765"
A = tableau_interval("radau", s)
cert = json.loads((root / "radau3_end_1.445765.json").read_text())
assert cert["method"] == "radau" and cert["s"] == s and cert["kind"] == "end"
c = Fraction(cert["c"])
assert c == Fraction(exact_upper) <= Fraction(hi)
d = [Fraction(x) for x in cert["dhat"]]
assert all(x > 0 for x in d)
last = Fraction(0)
for left, right, scale in cert["boxes"]:
    a, b, sigma = map(Fraction, (left, right, scale))
    assert a == last and b > a and sigma > 0
    for theta in (a, b):
        assert ldl_pd(Lprime(A, R.q(theta), [R.q(sigma*x) for x in d], R.q(c), "end", R.q(1), R.q(0)))
    last = b
assert last == 1

# Recover a single residual direction from the stored exact dyadic K and W
# using floating point. Its subsequent evaluation uses outward interval arithmetic.
with np.load(root / "primal_radau3_end.npz", allow_pickle=False) as saved:
    K, W = saved["K"], saved["W"]
N = 2*s
n = s*N
Af = np.array([[float(a) for a in row] for row in A])
G = np.zeros((n, n))
for i in range(s):
    G[i*N:(i+1)*N, i*N:(i+1)*N] = -K[i] @ K[i].T + (W[i] - W[i].T)
AI = np.kron(Af, np.eye(N))
Z = (1 - float(th))*np.eye(n) + float(th)*AI
B = np.kron(Af[-1:, :], np.eye(N))
wt = np.repeat(np.sqrt(Af[-1]), N)
_, _, V = np.linalg.svd(B @ np.linalg.solve(Z - G @ AI, G @ AI / wt))
rf = V[0]/wt

# A rational primal pair gives strict monotonicity directly after a tiny
# inward shift in r. Exact feasibility does not depend on the linear solve.
with mp.workdps(65):
    Am = tableau_mp("radau", s, 65)
    AI = mp.matrix(n)
    Gm = mp.matrix(n)
    for i in range(s):
        Ki, Wi = mp.matrix(K[i].tolist()), mp.matrix(W[i].tolist())
        Gi = -Ki*Ki.T + (Wi-Wi.T)
        for j in range(s):
            for k in range(N):
                AI[i*N+k, j*N+k] = Am[i, j]
        for j in range(N):
            for k in range(N):
                Gm[i*N+j, i*N+k] = Gi[j, k]
    tm = mp.mpf(th.numerator)/th.denominator
    Z = (1-tm)*mp.eye(n) + tm*AI
    rm = mp.matrix(rf.tolist())
    vm = mp.lu_solve(Z - Gm*AI, Gm*AI*rm)
    wm = Z*vm
    shift = mp.mpf("1e-12")
    dm = mp.inverse(Am)*mp.matrix([[wm[i*N+k] for k in range(N)] for i in range(s)])
    rr = [[R.q(Fraction(mp.nstr(rm[i*N+k]-shift*dm[i,k], 55))) for k in range(N)] for i in range(s)]
    vv = [[R.q(Fraction(mp.nstr(vm[i*N+k], 55))) for k in range(N)] for i in range(s)]

av = [[sum(A[i][j]*vv[j][k] for j in range(s)) for k in range(N)] for i in range(s)]
ar = [[sum(A[i][j]*rr[j][k] for j in range(s)) for k in range(N)] for i in range(s)]
zv = [[R.q(1-th)*vv[i][k]+R.q(th)*av[i][k] for k in range(N)] for i in range(s)]
constraints = [sum((ar[i][k]+av[i][k])*zv[i][k] for k in range(N)) for i in range(s)]
assert all(x.neg() for x in constraints)
norm_r = sum(A[-1][i]*rr[i][k]*rr[i][k] for i in range(s) for k in range(N))
norm_end = sum(t*t for t in av[-1])
assert norm_r.pos()
sharper = "1.44576496"
assert Fraction(sharper) > Fraction(lo)
assert (norm_end - R.q(Fraction(sharper)**2)*norm_r).pos()
with mp.workdps(25):
    lower = mp.sqrt(mp.mpf(norm_end.lo)/norm_r.hi)
    upper = mp.sqrt(mp.mpf(norm_end.hi)/norm_r.lo)
    print(f"s={s}: {len(cert['boxes'])} boxes exact [0,1] cover, interval LDL^T positive for c={exact_upper}; "
          f"strict witness: max inner product upper <= {max(t.hi for t in constraints)/ONE:.5g}, "
          f"ratio ~ {mp.nstr(lower, 17)}, squared ratio certified > {sharper}^2", flush=True)
