# Mathematical proof certificates

These programs verify finite mathematical statements used in *Sharp residual bounds for fields and time averages in kernel-compressed Radau integration of subdiffusion*, by Francesco Paolo Maiale, Nicola Guglielmi and Teresa Mautone. Numbering follows the December 2026 preprint. The tag `arxiv-v1` includes nine checkers. The earlier solver and seven checkers are preserved under `paper-2026-11-18`. The paper explains how each finite calculation proves a bound for an entire class of problems.

## Run the checks

From the repository root, use Python 3.11 or 3.12 to set up the verifier.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r proofs/requirements.txt
python -B proofs/verify.py
```

The command succeeds when each of the nine checks exits successfully. It prints the computations to standard output. Verification uses only the files in this directory and the three Python packages listed above. Python assertions must be enabled.

| Statement in the paper | What is checked | Command from the repository root |
|---|---|---|
| Proposition 3.3 and Lemma A.4 | Algebraic identities for the dissipative one-step bound and the signs of 1,314 coefficients in the stage estimate. Decimal displays of extrema are approximations. | `python -B proofs/dissipative_step.py` |
| Theorem 3.7, Lemmas A.8 and A.9 | Reconstruct the collocation matrix, check the projected resolvent identities and verify the whole-interval signs for the common maximizing frequency. The exact bounds are 1.402836374836 < C* < 1.402836374837. | `python -B proofs/sharp_run.py` |
| Historical November estimate | Polynomial identities, a Sturm count and the earlier upper bound below 4.8642. The numerical points in K6 illustrate the earlier analytic argument. | `python -B proofs/dissipative_run.py` |
| Lemma A.16 in Proposition 3.10 | Polynomial signs and invariant-region inequalities for the propagation of memory defects. | `python -B proofs/memory_propagation.py` |
| Proposition 3.11, Theorem 3.12, Appendix A.10 and Supplementary Appendix SC | Sharp one-step factors, the endpoint root, the two homogeneous energy tests, a finite two-step example and the trapezoid inequalities. | `python -B proofs/time_averages.py` |
| Earlier endpoint bracket | The rational intervals cover the full parameter range. Verified matrix positivity gives the upper bound 1.445765. A six-dimensional witness gives a lower bound above 1.44576496. | `python -B proofs/monotone_endpoint.py` |
| Earlier recovered-stage bracket | Verified matrix positivity gives the upper bound 1.118958. The explicit scalar witness in the script gives a lower bound above 1.11895702. | `python -B proofs/monotone_stage.py` |
| Appendix A.11, returned endpoint | An exact rational expansion has 69 positive monomials and proves the factor one for the RADAU5 returned endpoint in the dissipative case. | `python -B proofs/radau5_endpoint.py` |
| Appendix A.11, change of stage coordinates | The characteristic polynomial and outward-rounded interval evaluations bound the two transform factors by 1.3454 and 1.6266 in exact arithmetic. | `python -B proofs/radau5_transform.py` |

The sharp checker verifies the finite identities and inequalities. The proof in Appendix A.3 establishes positivity of the measure, the Cauchy representation, the common real basis, the operator-norm reduction and the limiting examples. Its sharp factor applies to exact recovery with real rational stability functions. Data from a frequency search are unnecessary.

The [time-average checker](time_averages.py) rebuilds the tableau, verifies a contraction in a rational box and checks the signs needed for the rank-one Schur complement and its two-dimensional equality case. The recovered and trial stage gains follow from a quadratic and a rank-one map, respectively. A separate finite example solves the full coupled equations for a positive rate, without using the root. The proof in Appendix A.10 extends these tests to arbitrary positive sums and step sequences. Supplementary Appendix SC gives the arithmetic and a counterexample for endpoint trapezoids. The two older monotone checkers are retained for independent comparison.

## Certificate inputs and provenance

The two JSON files in `certificates/` specify rational subintervals and multipliers for the endpoint and stage inequalities. At both ends of each subinterval the verifier certifies positive definiteness. The matrix is affine in the parameter there, so the same inequality holds throughout the subinterval.

`certificates/primal_radau3_end.npz` contains just two arrays, `K` and `W`, each of shape `(3, 6, 6)`. Their entries define the explicit monotone endpoint witness. A floating-point search proposes a direction. The checker converts the candidate to rational data and checks feasibility and the strict lower bound with outward-rounded intervals. These arrays are mathematical inputs to the proof.

The three input files are byte-for-byte copies of those used in the paper's certificate package. The seven earlier checkers come from that package, with standalone paths, source-only output, and the endpoint check restricted to the paper's three-stage method. The public checkers also use exact tests for coefficient signs in the propagation proof and rational witness evaluations for two auxiliary lower bounds in the dissipative step proof. The endpoint and stage programs share `monotone_matrix.py` and the fixed-point interval module `ivr.py`. Reproducing numerical experiments on PDE trajectories is a separate task.

Code is distributed under the repository MIT licence. Certificate and witness data are distributed under CC BY 4.0 with attribution to the three authors.
