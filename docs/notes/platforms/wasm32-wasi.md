# Platform Note: WebAssembly (`wasm32-wasi`)

- **Compiler:** `zig cc -target wasm32-wasi -std=c17 -O2 -ffp-contract=off -DAIM_DISABLE_POSIX -DAIM_DISABLE_DLOPEN -DAIM_DISABLE_PTHREADS -mexec-model=reactor`.
- **Runtime:** Node.js `>= 22` (`node:wasi`) and browser WebAssembly (`docs/playground.html`, `docs/wasm/aim.wasm`).
- **Portability:** Serial `aim_parallel_for` execution (zero `pthread` or `dlopen`), `uint64_t` scratch bounds checks (zero 32-bit `size_t > INT64_MAX` warnings), internal Tier-3 mathlib, BK natural-flow default for interactive client-side speed.
