# Kernel-compressed Radau solver for fractional diffusion

This Fortran solver advances a spatially discretized fractional diffusion problem with three-stage Radau IIA. It represents the memory kernel by a positive sum of exponentials and solves for the spatial field using a condensed stage system.

The `arxiv-v1` release accompanies *Sharp residual bounds for fields and time averages in kernel-compressed Radau integration of subdiffusion* by Francesco Paolo Maiale, Nicola Guglielmi and Teresa Mautone.

- [Build the solver](#run-the-solver) or [integrate a linear observation](USING.md#integrating-an-observation).
- [Verify the mathematical results](proofs/README.md) independently of the Fortran build.
- [Find the numerical records](#numerical-data) for the stopping tests, exposure estimates and solver comparisons.

## Run the solver

The build requires GNU Fortran, CMake 3.18 or later and the double-precision FFTW3 development files. From the repository root, build and test the default two-dimensional Dirichlet example.

```sh
FC=gfortran cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel 1
cmake -E chdir build ctest --output-on-failure
```

The [solver guide](USING.md) covers the Fortran interface, FFTW search paths, the periodic and cubic variants, and the scope of the error bounds.

## What changed in arxiv-v1

This revision keeps the November repair for small endpoint indicators. It reduces memory traffic in the linear rank-three recovery, reuses invariant norms in simplified Newton iterations and combines stencil operations in the coupled solves. It resets the optional stage workspace on grid changes and clears compression diagnostics when the next kernel needs no compression. The acceptance gates, solver defaults, tolerance policy and time controller are unchanged. The article identifies the builds used for its reported times.

For a fixed dissipative linear operator and fixed positive compression, Theorem 3.7 gives the **sharp exact-arithmetic run factor** 1.402836… multiplying the sum of step lengths times Radau-weighted residual norms. It applies to exact recovery on the same grid and allows intervening exactly solved A-stable steps with real rational stability functions. The rounding-inclusive trajectory report remains specific to the symmetric route. See [the assumptions](USING.md#what-the-bounds-cover).

The optional [stage integral](USING.md#integrating-an-observation) computes a linear spatial observation from accepted Radau stages. For monotone problems on prescribed grids, the sharp time-average factor is 1.66238380366… under the assumptions of Theorem 3.12. The solver reports the integral and mean. Verifying their algebraic error requires a separate defect calculation.

## Verify the proofs

The [proof index](proofs/README.md) maps each result to a checker and its mathematical inputs. With Python 3.11 or 3.12, run the following commands from the repository root in a fresh virtual environment.

```sh
python3 -m pip install -r proofs/requirements.txt
python3 -B proofs/verify.py
```

The [November tag](https://github.com/francescomaiale/radau-fractional/tree/paper-2026-11-18) preserves the earlier solver and seven checks. This release adds [the sharp linear run check](proofs/sharp_run.py) for Theorem 3.7 and [the sharp monotone checks](proofs/time_averages.py) for Proposition 3.11 and Theorem 3.12. All nine programs run with Python assertions enabled.

## Numerical data

The supporting Zenodo dataset has reserved DOI `10.5281/zenodo.24481097`. The DOI becomes active when the record is published. Appendix SB of the paper maps solver versions and study names to the archived runs.

| To reproduce | Files to use |
| --- | --- |
| Stopping indices for 720 GMRES histories at three targets | `radau-stopping.zip`, Section 5.1 and Supplementary Section S5.2 |
| Same-step enclosures for 102,395 linear attempts | `radau-enclosures.zip`, Table 2 and Table S1. It includes ten complete vector examples. |
| Four quadrature rules on twelve prescribed uptake grids | `radau-time-averages.zip`, Section 5.4 and Table S10 |
| Test inputs, plots and original campaign results | `radau-fractional-test-data-v1.zip`, with the original filenames shown below |
| Selective retimings in Table S8 | `runs-37` for 1e-7 and `runs-38` for 1e-6 and 1e-5 |
| The 833-endpoint L5 comparison at 60 and 90 digits | `runs-20` for the checkpoints and `runs-26` for the replay results |

The compact dataset retains its original numbering. Under `tables_and_figures/section6/`, `table5_target_times.csv` supplies Table S5, `figure4_*.csv` supplies Figure S2, `table7_held_out_times.csv` supplies Table S6, and `table6_*.csv` supplies Table S7 and the original counts in Table S8. The dataset guide and `RUN-ARCHIVES.csv` identify the 40 historical run archives. The benchmark timings use earlier builds designated v35 and v36, with separate retimings for selected cases.

## Citation and licenses

Please cite the [software version](CITATION.cff) you used. Source code is distributed under the [MIT License](LICENSE). Documentation and certificate data are distributed under [CC BY 4.0](LICENSE-DOCS-DATA). FFTW is an external dependency.
