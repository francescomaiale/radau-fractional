cmake_minimum_required(VERSION 3.18)
project(radau_fractional LANGUAGES Fortran)

# Select one implementation of the common Fortran modules per build.
set(RADAU_VARIANT "dirichlet" CACHE STRING "Spatial variant: dirichlet, periodic or cube3d")
set_property(CACHE RADAU_VARIANT PROPERTY STRINGS dirichlet periodic cube3d)
if(NOT RADAU_VARIANT MATCHES "^(dirichlet|periodic|cube3d)$")
  message(FATAL_ERROR "Set RADAU_VARIANT to dirichlet, periodic or cube3d")
endif()
if(NOT CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
  message(FATAL_ERROR "This build uses GNU Fortran's validated floating-point flags. Configure with FC=gfortran.")
endif()

find_path(FFTW3_INCLUDE_DIR fftw3.f03 REQUIRED)
find_library(FFTW3_LIBRARY NAMES fftw3 REQUIRED)

set(modules
  precision_mod kernel_approx tridiag_solver dst_backend frac_pde_2d
  general_operator dissipativity_check drift_preconditioner general_direct
  spatial_backend stage_adi_backend complex_shift_solvers nonlinear_reaction_2d
  radau_run_witness fast_stage radau_iia5_2d)
if(RADAU_VARIANT STREQUAL "periodic")
  list(APPEND modules boundary_mode campaign_switches)
elseif(RADAU_VARIANT STREQUAL "cube3d")
  list(APPEND modules grid3d_backend)
endif()

add_library(radau_fractional STATIC)
foreach(module IN LISTS modules)
  set(variant_source "${CMAKE_CURRENT_SOURCE_DIR}/variants/${RADAU_VARIANT}/${module}.f90")
  if(EXISTS "${variant_source}")
    target_sources(radau_fractional PRIVATE "${variant_source}")
  else()
    target_sources(radau_fractional PRIVATE "src/${module}.f90")
  endif()
endforeach()

set(module_dir "${CMAKE_CURRENT_BINARY_DIR}/modules")
set_target_properties(radau_fractional PROPERTIES Fortran_MODULE_DIRECTORY "${module_dir}")
target_include_directories(radau_fractional PUBLIC "${module_dir}" PRIVATE "${FFTW3_INCLUDE_DIR}")
target_compile_options(radau_fractional PRIVATE -std=f2008 -ffree-line-length-none
  -ffp-contract=off -fprotect-parens -fno-fast-math)
target_link_libraries(radau_fractional PUBLIC "${FFTW3_LIBRARY}")

if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
  add_executable(diffusion_example examples/diffusion_problem.f90 "examples/${RADAU_VARIANT}.f90")
  target_link_libraries(diffusion_example PRIVATE radau_fractional)
  enable_testing()
  add_test(NAME fractional_diffusion_mode COMMAND diffusion_example)
endif()
