# matrix-generation

A C++ library for generating test matrices with desired properties.

It is based on John Burkardt's code: generation of symmetric and nonsymmetric
matrices with a given eigenvalue structure, random orthogonal matrices, and
upper-triangular matrices.

## Features

- `r8symm_gen` — generates a symmetric matrix `A = Q · diag(λ) · Qᵀ`
  with given mean and standard deviation of eigenvalues;
- `r8nsymm_gen` — generates a nonsymmetric matrix `A = Qᵀ · T · Q`
  with a given real eigenvalue structure;
- `r8mat_orth_uniform` — generates a random orthogonal matrix;
- helper functions for working with vectors and matrices.

## Requirements

- CMake 3.16+
- A compiler with C++23 support (GCC 13+, Clang 16+)

## Build

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release
```

## Tests

Tests use GoogleTest (fetched via FetchContent). To run the tests:

```bash
ctest --test-dir build --output-on-failure
```

## Installation

```bash
cmake --install build
```

## Repository structure

- `test_eigen.cpp`, `test_eigen.hpp` — library source code;
- `tests/test_matrix_properties.cpp` — matrix property tests;
- `.sourcecraft/ci.yaml` — CI/CD configuration (build and test run).

## License

This project is distributed under the MIT License. The source code is based on
the work of John Burkardt (MIT). See the `LICENSE` file for details.