# Kernel-compressed Radau solver for fractional diffusion

This Fortran solver advances a spatially discretized fractional diffusion problem with three-stage Radau IIA. It represents the memory kernel by a positive sum of exponentials and solves for the spatial field using a condensed stage system.

## Run the solver

With GNU Fortran, CMake and the FFTW3 development files installed, build and test the default 2D Dirichlet example from the repository root:

```sh
FC=gfortran cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
cmake -E chdir build ctest --output-on-failure
```

The [solver guide](USING.md) covers the callable Fortran interface, the 2D periodic and cubic 3D builds, and the scope of the error bounds. The proof checkers are optional and have separate dependencies.

The initial release contains solver v36 with the 18 November 2026 correction to the evaluation of very small endpoint error bounds in the 2D solver. The accompanying paper identifies the earlier builds used for its reported timings.

## Verify the proofs

The [proof index](proofs/README.md) maps results in *Sharp residual bounds and certified acceptance for kernel-compressed Radau integration of fractional diffusion* to their checkers and mathematical inputs. The interval certificates and explicit examples in that directory let a reader verify the bounds independently of the Fortran solver.

The tag `paper-2026-11-18` identifies the solver and proof files accompanying the frozen article. Use the `main` branch for subsequent solver updates. The authors retain the numerical experiment records and can provide them privately to referees on request.

## Authors and licensing

Francesco Paolo Maiale, Nicola Guglielmi and Teresa Mautone. Source code is licensed under the [MIT License](LICENSE). Documentation and certificate data are licensed under [CC BY 4.0](LICENSE-DOCS-DATA).
