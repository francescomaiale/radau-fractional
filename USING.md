# Using the Fortran solver

The default build uses a rectangular 2D grid with homogeneous Dirichlet boundary conditions. It builds the static library `radau_fractional` and a small Fortran program that advances a diffusion mode with fractional order 1/2 to time 0.01. The program checks the returned solution against the analytic solution of the spatially discretized problem.

## Build and run

Use CMake 3.18 or later, GNU Fortran, and the double-precision FFTW3 library with its Fortran interface (`fftw3.f03`). FFTW is an external dependency. From the repository root, run

```sh
FC=gfortran cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
cmake -E chdir build ctest --output-on-failure
./build/diffusion_example
```

CMake selects the Fortran compiler on its first configuration. The compiler and FFTW must target the same architecture. For an FFTW installation outside the standard search paths, add `-DCMAKE_PREFIX_PATH=/path/to/fftw` (the prefix containing `include/` and `lib/`). On a Homebrew installation, `brew --prefix fftw` prints this prefix. The build sets GNU Fortran's floating-point options to preserve the arithmetic assumptions used by the solver. Use a serial solver invocation per process. The transform backend shares a plan cache between solver instances. Sequential integrations may change the grid size or the physical spacing. Finalize the previous solver and initialize the next solver with the new grid. In optional stage modes the solver invalidates grid-dependent cached quantities and resizes its workspace as needed. Concurrent calls in one process remain unsupported.

The CTest suite runs an analytic diffusion mode, kernel diagnostic checks and a repeated-integration test in stage modes 0 through 4. Each mode compares a sequence of seven integrations to five fresh processes, including a change of physical length at fixed dimension. It checks the final fields, accepted-step counts and Radau integrals bit for bit, plus the trajectory report for Dirichlet data. The Dirichlet suite also checks transform failure paths, zero-padded stencils with variable drift and a manufactured cubic reaction with rejected steps on both semilinear routes.

## Adapt the example

[The Dirichlet example](examples/dirichlet.f90) creates the grid and compressed kernel with `solver_init`, supplies the initial field with `solver_set_ic`, and calls `radau5_2d_integrate_variable` with a spatial diffusion coefficient, a source function, and time-stepping options. The time-stepping options and source callback are in [diffusion_problem.f90](examples/diffusion_problem.f90). Read the final field from `solver%u_current_arr` after a successful return. `solver_finalize` releases the solver's storage.

The example enables the linear rank-3 acceptance indicator and accumulates the algebraic error bound using `RadauValidatedBound`. The bound compares the computed field with the exact compressed Radau run on the same accepted time grid, under the arithmetic assumptions in the paper. The separate eigenmode error printed by the example also includes time-discretization and kernel-compression errors.

To call the library from a CMake project, place this repository in a subdirectory and link its target. CMake passes the library's Fortran module directory and FFTW dependency to the client.

```cmake
add_subdirectory(radau-fractional)
add_executable(my_solver main.f90)
target_link_libraries(my_solver PRIVATE radau_fractional)
```

## Integrating an observation

For subdiffusion ($0<\alpha<1$), pass `observation_weights` to any of `radau5_2d_integrate`, `radau5_2d_integrate_variable`, `radau5_2d_integrate_general` or `radau5_2d_integrate_general_nonlinear`. This trailing keyword is optional. Recompile clients against the revised module because `Radau2DStats` has new fields. No additional storage is reserved in the reusable workspace.

Supply a finite real array with the same shape as the physical field. The functional is `sum(observation_weights * field)`. Include any spatial quadrature, scaling or normalization in these weights. The following example uses a uniform grid mean.

```fortran
weights = 1.0_dp / real(size(weights),dp)
call radau5_2d_integrate_variable(solver, diffusion, source, options, stats, info, &
    observation_weights=weights)
if (info == RADAU_SUCCESS .and. stats%stage_integral_valid) then
    print *, stats%stage_integral, stats%stage_mean
end if
```

For a spatial weight vector $\ell$ and recovered fields $U_{ni}$ the solver returns

$$
 I=\sum_{n\ \mathrm{accepted}}h_n\sum_{i=1}^3 b_i\,\ell^T U_{ni},
 \qquad T=\sum_{n\ \mathrm{accepted}}h_n.
$$

`stage_integral` is $I$, `stage_duration` is $T$ and `stage_mean` is $I/T$. The sums use compensation. On the modal route the solver transforms the weights once and uses the orthonormal transform's dot-product identity. All other routes use the recovered fields in physical coordinates. The readout adds one spatial pass per completed trial without storing the trajectory. The solver drops rejected trials and replaces the pending sums on a stage retry.

- Check `info` and `stage_integral_valid`. A call that stops early can return an integral for the prefix actually committed to the solver. When valid, `observed_steps` equals the accepted count even when history output was truncated.
- Calls start with zero observation sums, including continuations using the same workspace. Add integrals and durations across calls before forming a run mean. On a zero-step call, when observation is disabled or when no finite readout is available, the flag is false and all four numeric fields are zero.
- An incompatible order, wrong shape or nonfinite weights give `RADAU_BAD_INPUT`. The output is a floating-point estimate. It is independent of the endpoint acceptance gates.
- [The observation test](tests/test_observation.f90) covers signed and strided weights, rejection, continuations and empty calls. [The nonlinear test](tests/test_newton.f90) checks the mean for a cubic reaction.

## What the bounds cover

The sharp exact-arithmetic result compares two compressed runs on the same realized grid with the same prescribed stage forcing, consistent initial memories, fixed positive compression and fixed linear operator. With exact recovery, the mass-norm endpoint difference is at most

$$
 C \sum_n h_n \left(\sum_{i=1}^{3} b_i\|r_{n,i}\|_{\mathsf M}^2\right)^{1/2}.
$$

Here `r` is the condensed residual. For three-stage Radau IIA the sharp factor is 1 for a self-adjoint nonpositive operator and 1.402836… for the full dissipative class. The latter is defined by the exact maximum in the paper. For a numerical upper bound use 1.402837. The propagating stability functions must be real rational for this sharp dissipative estimate. The residual entries and spatial spectrum may be complex. The paper gives a separate, larger upper bound for general complex stability functions.

`RadauValidatedBound` includes additional terms for the computed recovery and memory rounding under the paper's arithmetic hypotheses. Its symmetric linear requirements remain in force. The general dissipative exact-arithmetic theorem alone does not certify a floating-point trajectory. Neither estimate covers time discretization, kernel approximation, spatial error or a nonlinear run.

### Monotone reactions and time averages

Proposition 3.11 and Theorem 3.12 assume a fixed positive compression, prescribed grid and input, an exact discrete solution and dissipative stage differences between it and the trial. For arbitrary trial stages $Y$ replay the memory recurrence with loads $F(Y)$ in exact arithmetic to define $U$. Set $p_n=(A^{-1}\otimes I)(Y_n-U_n)$ and $\mathcal D=\sum_n\|p_n\|_{\Pi\otimes M}$, with $\Pi=\operatorname{diag}(b)$. For condensed candidates with consistent input and exact recovery, $p_n=h_n r_n$.

| Fortran constant | Quantity bounded after multiplication by the defect budget |
|---|---|
| `C_MONOTONE_ENDPOINT` | One-step recovered endpoint error |
| `C_MONOTONE_RECOVERED` | One-step Radau-weighted norm of the recovered stage error |
| `C_MONOTONE_TRIAL` | One-step Radau-weighted norm of the trial stage error |
| `C_MONOTONE_MEAN` | Error of the normalized Radau mean, for trial or recovered stages |
| `C_MONOTONE_STAGES` | Root mean square over time and stages, for trial or recovered stages |

These constants round the sharp mathematical factors upwards. Use one step's defect norm for the first three rows. Use the entire budget for the last two. The integrated linear observation has allowance $T\|\ell\|_{M^{-1}} C_{\rm av}\mathcal D$. A bound on the final field for an arbitrary monotone run cannot be inferred from the one-step result.

The scalar API computes the observation. It does not evaluate $\mathcal D$ or certify the nonlinear trajectory. To audit stored fields, treat those fields as the trials and bound the replay and readout rounding separately. The `radau-time-averages.zip` companion supplies the twelve examples in Supplementary Table S9 and the offline checks.

## Other spatial variants

Choose one variant per build directory. The default sources are under `src/`. Variant directories contain only the modules that differ from the default or add new functionality.

| CMake configuration option | Calling the variant |
|---|---|
| `-DRADAU_VARIANT=dirichlet` (default) | [2D Dirichlet](examples/dirichlet.f90) uses the variable-diffusion interface on interior grid points. |
| `-DRADAU_VARIANT=periodic` | [2D periodic](examples/periodic.f90) sets the periodic flag before constructing the grid and uses the general-operator interface with its transform preconditioner. |
| `-DRADAU_VARIANT=cube3d` | [3D cube](examples/cube3d.f90) initializes the cubic-grid backend for homogeneous Dirichlet data. The variable-diffusion interface stores each field as `(n, n*n)`, with the second index `j + n*(k-1)`. |

For example, configure with `FC=gfortran cmake -S . -B build-periodic -DCMAKE_BUILD_TYPE=Release -DRADAU_VARIANT=periodic`, then build and test in `build-periodic`.

The 2D solver also has interfaces for general linear spatial operators and for reaction problems. The option types and entry points are declared in [radau_iia5_2d.f90](src/radau_iia5_2d.f90). The numerical assumptions of the linear endpoint and trajectory bounds are specific to the selected operator and path.
