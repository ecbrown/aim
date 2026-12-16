# Compiler Note: Fortran / LP64-ILP64 Interop

- **Default Model (`AIM_INT_MODEL=ILP64`):** `aim_int` (`int64_t`) and `aim_host_int` (`64` bits) match Fortran `INTEGER*8` (`-fdefault-integer-8` / `-i8`) and Julia `Int64`.
- **LP64 Hosted Mode (`-DAIM_HOSTED_LP64_COMPAT=ON`):** Switches `aim_host_int` to `int32_t` (`AIM_DEFAULT_INT_BITS = 32`) while retaining strict checked runtime conversion into Tier 1/2/3 LAPACK/BLAS routines (`AIM_ERR_RANGE` on overflow).
- **MPI / Fortran C-ABI Bridges:** Never pass bare C `int` or `long` in public headers; pass explicit `int32_t` or `int64_t` matching `ISO_C_BINDING` (`c_int32_t`, `c_int64_t`, `c_double`).
