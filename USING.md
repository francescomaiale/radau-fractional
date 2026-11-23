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

CMake selects the Fortran compiler on its first configuration. The compiler and FFTW must target the same architecture. For an FFTW installation outside the standard search paths, add `-DCMAKE_PREFIX_PATH=/path/to/fftw` (the prefix containing `include/` and `lib/`). On a Homebrew installation, `brew --prefix fftw` prints this prefix. The build sets GNU Fortran's floating-point options to preserve the arithmetic assumptions used by the solver. Use a serial solver invocation per process. The transform backend shares a plan cache between solver instances.

## Adapt the example

[The Dirichlet example](examples/dirichlet.f90) creates the grid and compressed kernel with `solver_init`, supplies the initial field with `solver_set_ic`, and calls `radau5_2d_integrate_variable` with a spatial diffusion coefficient, a source function, and time-stepping options. The time-stepping options and source callback are in [diffusion_problem.f90](examples/diffusion_problem.f90). Read the final field from `solver%u_current_arr` after a successful return. `solver_finalize` releases the solver's storage.

The example enables the linear rank-3 acceptance indicator and accumulates the algebraic error bound using `RadauValidatedBound`. The bound compares the computed field with the exact compressed Radau run on the same accepted time grid, under the arithmetic assumptions in the paper. The separate eigenmode error printed by the example also includes time-discretization and kernel-compression errors.

To call the library from a CMake project, place this repository in a subdirectory and link its target. CMake passes the library's Fortran module directory and FFTW dependency to the client.

```cmake
add_subdirectory(radau-fractional)
add_executable(my_solver main.f90)
target_link_libraries(my_solver PRIVATE radau_fractional)
```

## Other spatial variants

Choose one variant per build directory. The default sources are under `src/`. Variant directories contain only the modules that differ from the default or add new functionality.

| CMake configuration option | Calling the variant |
|---|---|
| `-DRADAU_VARIANT=dirichlet` (default) | [2D Dirichlet](examples/dirichlet.f90) uses the variable-diffusion interface on interior grid points. |
| `-DRADAU_VARIANT=periodic` | [2D periodic](examples/periodic.f90) sets the periodic flag before constructing the grid and uses the general-operator interface with its transform preconditioner. |
| `-DRADAU_VARIANT=cube3d` | [3D cube](examples/cube3d.f90) initializes the cubic-grid backend for homogeneous Dirichlet data. The variable-diffusion interface stores each field as `(n, n*n)`, with the second index `j + n*(k-1)`. |

For example, configure with `FC=gfortran cmake -S . -B build-periodic -DCMAKE_BUILD_TYPE=Release -DRADAU_VARIANT=periodic`, then build and test in `build-periodic`.

The 2D solver also has interfaces for general linear spatial operators and for reaction problems. The option types and entry points are declared in [radau_iia5_2d.f90](src/radau_iia5_2d.f90). The numerical assumptions of the linear endpoint and trajectory bounds are specific to the selected operator and path.
