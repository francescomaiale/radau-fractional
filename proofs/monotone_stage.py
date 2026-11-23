"""Verify the Radau IIA three-stage norm bracket with outward rational intervals."""

import json
from fractions import Fraction
from pathlib import Path

from ivr import ONE, R, ldl_pd, tableau_interval
from monotone_matrix import Lprime

if not __debug__:
    raise RuntimeError("Run this certificate without Python optimization (-O).")

cert_path = Path(__file__).resolve().parent / "certificates/radau3_stage_1.118958.json"
cert = json.loads(cert_path.read_text())
assert (cert["method"], cert["s"], cert["kind"]) == ("radau", 3, "stage")
c = Fraction(cert["c"])
assert c == Fraction("1.118958")
direction = [Fraction(x) for x in cert["dhat"]]
assert len(direction) == 3 and all(d > 0 for d in direction)

A = tableau_interval("radau", 3)
left = Fraction(0)
for a, b, scale in cert["boxes"]:
    start, end, sigma = map(Fraction, (a, b, scale))
    assert start == left and start < end and sigma > 0
    d = [R.q(sigma*x) for x in direction]
    for theta in (start, end):
        L = Lprime(A, R.q(theta), d, R.q(c), "stage", R.q(1), R.q(0))
        assert ldl_pd(L)
    left = end
assert left == 1
print(f"Upper: c = 1.118958, affine coverage of [0,1] in {len(cert['boxes'])} box, interval LDL^T positive at its ends.")

# Explicit scalar step: h=w=1, gamma=1e-12, zero incoming state,
# F_i(u)=-kappa*u at stages 1 and 3 and F_2(u)=0. Choose candidate x=r+v
# with Z*v=diag(-kappa,0,-kappa)*A*(r+v), Z=I+gamma*A. The exact stage
# and exact endpoint are zero. Then Phi(x)=v, its residual is r, and its
# recovered stages are A*v. Divide active rows by kappa for the solve.
gamma = Fraction(1, 10**12)
kappa = 10**12
rational_r = [Fraction(t) for t in ("0.65414726", "-1.27366099", "-0.26106982")]
r = [R.q(t) for t in rational_r]
Z = [[R.q(int(i == j)) + R.q(gamma)*A[i][j] for j in range(3)] for i in range(3)]
system = [[Z[i][j] if i == 1 else A[i][j] + Z[i][j]/kappa for j in range(3)] for i in range(3)]
rhs = [R.q(0) if i == 1 else -sum(A[i][j]*r[j] for j in range(3)) for i in range(3)]


def det3(m):
    a, b, c = m
    return (
        a[0]*(b[1]*c[2] - b[2]*c[1])
        - a[1]*(b[0]*c[2] - b[2]*c[0])
        + a[2]*(b[0]*c[1] - b[1]*c[0])
    )


assert det3(Z).pos()
det = det3(system)
assert det.pos() or det.neg()
v = [
    det3([[rhs[i] if j == k else system[i][j] for j in range(3)] for i in range(3)])/det
    for k in range(3)
]
Av = [sum(A[i][j]*v[j] for j in range(3)) for i in range(3)]
norm_r2 = sum(bi*ri*ri for bi, ri in zip(A[-1], r))
norm_stage2 = sum(bi*vi*vi for bi, vi in zip(A[-1], Av))
assert norm_r2.pos()
lower = Fraction("1.11895702")
margin = norm_stage2 - R.q(lower**2)*norm_r2
assert margin.lo > R.q(Fraction("9.3e-10")).hi
print("Lower: h = w = 1, gamma = 1e-12, stage slopes (-1e12, 0, -1e12), "
      "r = (0.65414726, -1.27366099, -0.26106982).")
print(f"Interval squared-ratio margin at 1.11895702: > 9.3e-10 (enclosed value {margin.lo/ONE:.6g}).")
print("Verified stage-norm bracket [1.1189570, 1.118958].")
