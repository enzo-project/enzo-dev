# Enzo Repository Agent & Developer Guidelines (`AGENTS.md`)

## 1. Zero Compiler Warnings Policy (Mandatory)

**No compiler warnings are allowed anywhere in Enzo.** Every pull request and commit must compile with **zero warnings** across C, C++, and Fortran in optimized `Release` (`-O3`) builds with `-Wall` enabled.

### Scope
- Applies to the core simulation library and executable (`enzo_lib`, `enzo` in `src/enzo/`) **and** all auxiliary targets built by CMake:
  - `inits` (`src/inits/`)
  - `enzohop` (`src/enzohop/`)
  - `ring` (`src/ring/`)
  - `anyl` (`src/anyl/`)
  - `P-GroupFinder` (`src/P-GroupFinder/`)
  - `lcaperf` tools (`src/lcaperf/`)
- Applies across all supported CMake compile-time configurations (32/64-bit grid precision, 32/64/128-bit particle precision, 32/64-bit integers and particle IDs, MPI on/off, radiative transfer on/off, and Grackle/HYPRE integrations).

### Root-Cause Fixes Only — No Suppressions
- **Never** add `-Wno-*` or `-w` flags to `CMakeLists.txt` for Enzo source files (the sole historical exemption is the third-party vendor FFTE kernel `ffte4X.F` / `ffte4X.F90`).
- **Never** silence warnings with `#pragma GCC diagnostic ignored` or `#pragma clang diagnostic ignored` (the sole narrow exception is the GCC-only `-Wformat-truncation` guard inside `ENZO_VFAIL` in `src/enzo/macros_and_parameters.h`, which is wrapped in `#if defined(__GNUC__) && !defined(__clang__)`).
- **Never** paper over unused variables with `(void)var;` casts; remove dead variables and unused assignments cleanly while preserving any function-call side effects (`sscanf`, `H5*`, `MPI_*`, etc.).
- Fix warnings at their root cause:
  - Use `delete [] ptr;` (never scalar `delete ptr;`) for every array allocated with `new T[n]`.
  - Initialize local field-index outputs (`DensNum = 0`, `HINum = 0`, etc.) and pointers (`= NULL`) at declaration, after verifying that conditional branches are not missing genuine assignments.
  - Use `const char *` for string literal pointers and label tables.
  - Size string buffers generously and prefer `snprintf(buf, sizeof(buf), ...)` over unbounded `sprintf` / `strcpy` / `strcat`.
  - Add explicit braces `{}` whenever nested `if`/`else` or multi-line indentation is ambiguous.

---

## 2. Enzo Precision Macros & Format Specifier Rules

Enzo redefines fundamental C types (`int` and `float`) via preprocessor macros in `src/enzo/macros_and_parameters.h` depending on CMake options (`ENZO_INTEGERS`, `ENZO_PRECISION`, `ENZO_PARTICLES`, `ENZO_PARTICLE_IDS`). Hardcoding `%d`, `%lld`, `%f`, or `%lf` on precision-dependent types will introduce compiler warnings—or stack memory corruption in `sscanf`—when CMake options change.

### Integer Format Matrix

| Enzo / C Type | CMake Control | Underlying C Type | `printf` / `sscanf` Specifier |
| :--- | :--- | :--- | :--- |
| `int` / `Eint` | `ENZO_INTEGERS=32` (`SMALL_INTS`) or `64` (`LARGE_INTS`) | `int` (32-bit) or `long long int` (64-bit) | `%" ISYM "` |
| `PINT` (particle ID) | `ENZO_PARTICLE_IDS=32` or `64` | `int` (32-bit) or `long long int` (64-bit) | `%" PISYM "` |
| `Eint32` / `MPI_Arg` | Fixed 32-bit | `int` | `%d` |
| `long_int` / `Eint64` | Fixed 64-bit | `long long int` | `%lld` |
| `size_t` | Platform `size_t` | `unsigned long` | `%zu` |
| `hid_t` (HDF5 handle) | HDF5 ABI | `long int` / `int64_t` | `%ld` (with `(long)` cast if needed) |
| `herr_t` (HDF5 status) | HDF5 ABI | `int` | `%d` |
| `hsize_t` (HDF5 size) | HDF5 ABI | `unsigned long long` | `%llu` (with `(unsigned long long)` cast if needed) |

### Floating-Point Format Matrix

| Enzo / C Type | CMake Control | Underlying C Type | `printf` Specifier | `sscanf` Specifier |
| :--- | :--- | :--- | :--- | :--- |
| `float` / `Eflt` | `ENZO_PRECISION=32` (`CONFIG_BFLOAT_4`) or `64` (`CONFIG_BFLOAT_8`) | `float` or `double` | `%" FSYM "`, `%" GSYM "` (`%g`), or `%" BGOUTSYM "` (`.9g` / `.17g`) for full-precision output (**never** cast to `(FLOAT)` for `GOUTSYM`, which narrows 64-bit values under `ENZO_PARTICLES=32`) | `%" FSYM "` (**never** hardcode `%f` or `%lf`) |
| `FLOAT` (positions/time) | `ENZO_PARTICLES=32`, `64`, or `128` (`CONFIG_PFLOAT_4/8/16`) | `float`, `double`, or `long double` | `%" PSYM "` or `%" GOUTSYM "` (**never** `%" GSYM "`, which is `"g"` and mismatches `long double` under `CONFIG_PFLOAT_16`) | `%" PSYM "` (**never** hardcode `%f` or `%lf`) |
| `Eflt32` / `float32` | Fixed 32-bit | `float` | `%f` / `%g` / `%.9g` | `%f` |
| `double` / `Eflt64` | Fixed 64-bit | `double` | `%f` / `%lf` / `%g` / `%.17g` (**never** cast to `(FLOAT)`, which overflows >3.4e38 values such as `GlobalMassUnits` to `inf` under `ENZO_PARTICLES=32`) | `%lf` |

### C++11 String Literal Suffix Rule
Always place spaces between string quotes and format macros so C++11+ does not parse the macro as a user-defined literal suffix:
```cpp
// Correct:
fprintf(stdout, "Grid %" ISYM ": dt = %" GSYM ", pos = %" PSYM "\n", grid_id, dt, pos);

// Wrong (triggers -Wliteral-suffix):
fprintf(stdout, "Grid %"ISYM": dt = %"GSYM"\n", grid_id, dt);
```

### Fortran–C/C++ Interface Types
Fortran sources (`.F`, `.F90`) do **not** redefine built-in `integer` or `real`. Always `#include "fortran_types.def"` after `implicit none` and match C/C++ types and literal suffixes explicitly:
- `float` $\leftrightarrow$ `R_PREC` (constants: `1.0_RKIND`)
- `FLOAT` $\leftrightarrow$ `P_PREC` (constants: `1.0_PKIND`)
- `int` $\leftrightarrow$ `INTG_PREC` (constants: `1_IKIND`)
- `logical` $\leftrightarrow$ `LOGIC_PREC` (constants: `.true._LKIND`)

### Header Ordering
Include standard C/C++ and external library headers (`<stdio.h>`, `<hdf5.h>`, `<mpi.h>`, `<grackle.h>`) **before** `macros_and_parameters.h` so `#define int long_int` and `#define float double` never corrupt external library prototypes.

---

## 3. Build & Verification Checklist

Always bound parallel build jobs explicitly (e.g., `--parallel 8` or `-j 12`, never unconstrained `-j`).

1. **Full Clean `Release` Build (0 Warnings Required)**:
   ```bash
   cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
   cmake --build build --parallel 8 2>&1 | tee build.log
   grep -iE "warning:" build.log   # Must produce 0 matches
   ```
2. **Configuration Matrix Check (When Touching Type- or `#ifdef`-Sensitive Code)**:
   Verify zero warnings across non-default CMake configurations (each in its own build directory):
   - `-DENZO_INTEGERS=32 -DENZO_PARTICLE_IDS=32` (matches CircleCI `test-suite`)
   - `-DENZO_PRECISION=32 -DENZO_PARTICLES=32`
   - `-DENZO_PRECISION=32 -DENZO_PARTICLES=128`
   - `-DENZO_PRECISION=64 -DENZO_PARTICLES=128`
   - `-DENZO_USE_MPI=OFF -DENZO_USE_HYPRE=OFF`
   - `-DENZO_TRANSFER=OFF`
   - `-DENZO_USE_GRACKLE=ON` and `-DENZO_USE_HYPRE=ON` (when installed)
3. **Test Suite & Documentation**:
   - Run affected tests or the CircleCI `push` suite via `run/test_runner.py`.
   - Build Sphinx docs with warnings-as-errors (`python -m sphinx -M html doc/manual/source doc/manual/source/_build -W`) when modifying documentation.
