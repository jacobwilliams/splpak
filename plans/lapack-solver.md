# Plan: optional LAPACK least-squares solvers

Addresses [#6 Alternate least-squares solver](https://github.com/jacobwilliams/splpak/issues/6).

## Summary

`splcw` builds an overdetermined linear system one row at a time and solves it with `suprls`, a 1972 row-streaming Householder/Givens solver. `suprls` treats every row as dense, runs at about 1.4 GFLOP/s, and becomes the bottleneck for more than a few hundred coefficients.

The plan is to add two solvers that use LAPACK, available only when the library is built with a preprocessor flag:

| Solver | Method | Accuracy | Memory | Speedup (measured) |
|---|---|---|---|---|
| `suprls` (default, unchanged) | streaming Householder/Givens | reference | ~n²/2 | 1× |
| `qr` | streaming blocked QR (`?tpqrt`) | same as `suprls` | ~n² | 10–70× (est., see below) |
| `normal` | sparse normal equations + Cholesky (`?posv`) | loses digits on ill-conditioned problems | n² | 100–2000× |

Here `n = ncol = product(nodes)`. The default build stays pure Fortran with no dependencies.

## Background: prototype results

A prototype collected the rows inside `suprls` and solved them with Apple Accelerate LAPACK. The data was scattered points in a ball, with `xtrap = 1e-4` and `-O2`.

| Problem | n | rows | `suprls` | QR (`dgels`) | Normal eqs (`dposv`) |
|---|---|---|---|---|---|
| 2D 20×20 | 400 | 2,504 | 0.28 s | 0.026 s (11×) | 0.002 s (120×) |
| 2D 30×30 | 900 | 5,954 | 4.2 s | 0.20 s (21×) | 0.006 s (690×) |
| 2D 40×40 | 1600 | 11,434 | 41.6 s | 0.57 s (73×) | 0.019 s (2,150×) |
| 3D 8×8×8 | 512 | 4,878 | 1.2 s | 0.039 s (31×) | 0.009 s (130×) |
| 3D 10×10×10 | 1000 | 8,492 | 8.0 s | 0.19 s (42×) | 0.020 s (400×) |

- The coefficients agreed with `suprls` to within 1e-12 in every case.
- With every test suite forced through each solver:
  - QR passed every accuracy check.
  - The normal equations lost digits on the ill-conditioned multilinear tests: 4D went from 2.5e-12 to 1.6e-8, and 5D from 5e-11 to 8.8e-7.
- The prototype used `dgels` on the full stacked matrix, which needs rows×n memory (146 MB for n = 1600). The streaming QR design below avoids that. Its speed still needs to be measured, but it uses the same BLAS3 kernels.
- Accelerate is a very fast LAPACK. OpenBLAS should be comparable, but reference (netlib) BLAS will be noticeably slower for the QR path. The normal-equations speedup comes mostly from the sparsity of the rows, so it depends much less on the BLAS used.

## Goals

- A faster solver option with the same accuracy as `suprls` (`qr`).
- A much faster option for large problems that can accept some loss of accuracy (`normal`).
- Better detection of nearly singular systems for the new solvers. `suprls` only detects an exactly zero pivot.
- No change in behaviour or dependencies for the default build or for existing callers.

## Non-goals

- Replacing `suprls`. It stays the default and the only solver in a build without LAPACK.
- Changing the fitting algorithm: the basis functions, the `xtrap` constraints, and the weights all stay the same.
- Sparse direct solvers such as SuiteSparse.

## Design

### Build: an optional preprocessor flag

fpm doesn't support optional dependencies, so the LAPACK code is compiled only with the `SPLPAK_USE_LAPACK` macro. The user supplies the libraries:

```
fpm build --flag "-DSPLPAK_USE_LAPACK" --link-flag "-llapack -lblas"   # or -lopenblas
fpm build --flag "-DSPLPAK_USE_LAPACK" --link-flag "-framework Accelerate"   # macOS
```

- Without the flag, the module contains no LAPACK references, so nothing extra needs linking.
- LAPACK routines are chosen by real kind:
  - `REAL64`: `d*` routines.
  - `REAL32`: `s*` routines.
  - `REAL128`: no LAPACK. Requesting a LAPACK solver returns the "not available" error.
- The interfaces are declared explicitly in a small `#ifdef` block (`dtpqrt`, `dtrtrs`, `dtrcon`, `dposv`, `dpocon`, and their `s` equivalents), so argument mismatches are caught at compile time.
- Assume 32-bit LAPACK integers (LP64). ILP64 support is out of scope for now. Document it.

### API

Add an optional `solver` argument to `splcc`/`splcw` (and so to `initialize`), plus public constants:

```fortran
integer,parameter,public :: SPLPAK_SOLVER_SUPRLS = 1  !! default
integer,parameter,public :: SPLPAK_SOLVER_QR     = 2  !! requires SPLPAK_USE_LAPACK
integer,parameter,public :: SPLPAK_SOLVER_NORMAL = 3  !! requires SPLPAK_USE_LAPACK

call me%initialize(ndim,xdata,l1xdat,ydata,wdata,ndata,xmin,xmax,nodes,xtrap,&
                   coef,ncf,work,nwrk,ierror,solver=SPLPAK_SOLVER_QR)
```

- Add a logical function `splpak_lapack_available()`, so callers can check at run time.
- New error codes:
  - `108`: the requested solver isn't available in this build.
  - `109`: the system is singular or nearly singular (estimated `rcond` below a threshold). Only the new solvers report this.
- `work`/`nwrk`: the new solvers allocate their own storage, so `work` and `nwrk` are ignored and documented as "used only by `suprls`". This keeps the argument list unchanged. An alternative is to make `work`/`nwrk` optional for the new solvers; see open questions.
- `evaluate` (`splfe`/`splde`) is unchanged, since the coefficients mean the same thing.

### Refactor: build sparse rows in `splcw`

`splcw` currently zeroes and fills a dense `row(ncol)` for every equation. Instead it should produce the nonzeros of each row (`icol(:)`, `val(:)`, at most `4**ndim` entries) plus the right-hand side, and pass them to a small internal "row sink" that dispatches on the solver:

- `suprls`: scatter into a dense row and call `suprls` as today. Results stay bit-for-bit identical.
- `qr`: copy into the current block buffer.
- `normal`: accumulate straight into AᵀA and Aᵀb.

This keeps the data-row and constraint-row logic in `splcw` in one place, whichever solver is used.

### Solver `qr`: streaming blocked QR

Keep an (n+1)×(n+1) upper-triangular `R`, starting at zero, and a block buffer `B` of `nb` rows × (n+1) columns. The right-hand side is the last column.

- When the buffer is full, call `?tpqrt(m=nb, n=n+1, l=0, nb=ib, A=R, B=B, T=..., work=...)`. This folds the block into `R` (the triangular-pentagonal QR update). Nothing needs to be stored or applied afterwards, because the right-hand side is already a column of the factored matrix.
- At the end:
  - Flush the partial block.
  - Solve `R(1:n,1:n) x = R(1:n,n+1)` with `?trtrs`.
  - The residual norm is `|R(n+1,n+1)|`, which replaces `suprls`'s running error sum.
- Singularity: estimate `rcond` with `?trcon` on `R(1:n,1:n)`. Return `109` if it's below about `n·epsilon`. The exact threshold needs tuning against the existing tests.
- Fewer rows than columns: return the same error as `suprls` (`107`, "too few rows").
- Block size: tune `nb` (try 64–256) with the benchmark program.
- Memory: `R` is (n+1)² and the buffers are about 2·nb·(n+1). For n = 1600 that's about 25 MB, against about 10 MB for `suprls` and 146 MB for `dgels`.

### Solver `normal`: sparse normal equations

- Accumulate the upper triangle of `AᵀA` (n×n) and `Aᵀb` from the sparse rows. The cost per row is O(nnz²), with nnz ≤ 4^ndim.
- Solve with `?posv` (Cholesky). If the factorization fails (`info > 0`), return `109`.
- Estimate `rcond` with `?pocon`. Return `109` if it's below about `sqrt(epsilon)`, because accuracy is lost in proportion to the square of the condition number.
- The residual norm isn't available accurately. Return `-1` or compute it in a second pass if anyone needs it; it isn't currently exposed by `splcw`.
- Optional follow-up: a pure-Fortran Cholesky fallback, so a build without LAPACK can still use this solver. Most of its speedup comes from sparsity, so it would still be fast, just not as fast.
- Document clearly that this solver squares the condition number: use it for large, well-posed smoothing fits, and prefer `qr` when accuracy matters (small or zero `xtrap`, nearly singular data, high `ndim`).

## Testing

- Make the existing suites (`splpak_test_nd`, `splpak_test_fixes`, `splpak_test`, `splpak_test_linear`) run each check once per available solver:
  - `suprls` and `qr` keep the current tolerances.
  - `normal` gets looser tolerances on the ill-conditioned multilinear 4D/5D checks.
  - The "`nwrk` too small" checks apply to `suprls` only.
- New tests:
  - Solver selection: on every available solver, all three solvers agree to within tolerance on well-conditioned problems.
  - Requesting `qr`/`normal` without LAPACK returns `108`.
  - A nearly singular system (data-free corners with `xtrap = 0`) returns `109` from `qr` and `normal`. This is the case `suprls` misses today.
  - `qr` with a partial final block, `nb` larger than the number of rows, and fewer rows than columns.
  - `REAL32` builds use the `s*` routines.
- Benchmark program `example/benchmark_solvers.f90`, built only with the flag. It reproduces the table above, and its output goes in the README.

## Build and CI

- pixi: add a `lapack` feature or environment with `openblas` (or `liblapack` + `libblas`), plus tasks:
  - `test = "fpm test"`
  - `test-lapack = "fpm test --flag -DSPLPAK_USE_LAPACK --link-flag -lopenblas"`
- CI: add a matrix entry that builds and tests with `-DSPLPAK_USE_LAPACK` against OpenBLAS (`apt-get install libopenblas-dev`). Keep the existing pure-Fortran job, which also produces the coverage report. Coverage for the LAPACK paths can come from merging both jobs' `lcov` output.
- FORD: document `SPLPAK_USE_LAPACK` in `ford.md` (`preprocess: true` is already needed for `REAL32` etc.).

## Documentation

- README: a "LAPACK solvers (optional)" section covering build flags for Linux and macOS, how to choose a solver, the trade-offs table, and the benchmark results.
- `splcw` docstring: the `solver` argument, the new error codes, `work`/`nwrk` being used only by `suprls`, and accuracy guidance for `normal`.
- Changelog entry for the next minor release (2.2.0). The API change is additive.

## Phases

1. **Refactor** (no behaviour change)
   - [ ] Build sparse rows in `splcw`, and add the solver dispatch with only `suprls`.
   - [ ] Confirm all tests pass with bit-for-bit identical coefficients.
2. **API and build plumbing**
   - [ ] Solver constants, the optional `solver` argument, `splpak_lapack_available()`, and error `108`.
   - [ ] The `#ifdef SPLPAK_USE_LAPACK` block with the LAPACK interfaces for `REAL64` and `REAL32`.
   - [ ] pixi `lapack` environment and tasks.
3. **`normal` solver**
   - [ ] Sparse AᵀA accumulation, `?posv`, `?pocon`, and error `109`.
   - [ ] Tests, with looser tolerances where justified.
4. **`qr` solver**
   - [ ] Block buffer, `?tpqrt` updates, `?trtrs` solve, `?trcon` check, and the residual norm.
   - [ ] Tests: edge cases for block sizes and row counts.
   - [ ] Tune `nb`.
5. **Benchmarks, CI and docs**
   - [ ] `benchmark_solvers` example; record results for Accelerate and OpenBLAS (and netlib, if practical).
   - [ ] CI matrix job with OpenBLAS; merged coverage.
   - [ ] README, docstrings, changelog.

Phase 1 can be merged on its own. Phases 3 and 4 are independent, and `normal` is smaller, so doing it first proves out the plumbing.

## Open questions

1. **Default solver when built with LAPACK.** Keep `suprls`, so results don't depend on how the library was built, or use `qr`, so the LAPACK build is fast by default? Recommendation: keep `suprls`, and make the choice explicit.
2. **`work`/`nwrk` with the new solvers.** Ignore them (simplest, keeps the argument list), make them optional, or use `work` as the solvers' storage when it's large enough? Recommendation: ignore them and allocate internally.
3. **Singularity threshold** for `109` (the `rcond` cutoff). Should it be user-settable through an optional argument?
4. **Should `suprls` also get the `rcond` check** (from its final triangular factor), which would close the "nearly singular, `ierror = 0`" gap for the default solver too? That changes current behaviour, so it should be a separate decision.
5. **Pure-Fortran Cholesky fallback for `normal`.** Worth doing, so builds without LAPACK get a fast option?
