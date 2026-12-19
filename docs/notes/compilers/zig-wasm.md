# Compiler Note: Zig C17 (`wasm32-wasi`)

- **Invocation:** `zig cc -target wasm32-wasi -std=c17 -O2 -ffp-contract=off -Wall -Wextra -Wpedantic -Werror=vla -DAIM_DISABLE_POSIX -DAIM_DISABLE_DLOPEN -DAIM_DISABLE_PTHREADS -mexec-model=reactor -Wl,--export-dynamic`.
- **Array bounds:** On wasm32, check the sign of a signed count before converting it. For an allocation of `n` elements, compare the nonnegative count with `SIZE_MAX / sizeof(element)` before casting to `size_t` and multiplying.
- **No-Op Threading/DSO:** `-DAIM_DISABLE_PTHREADS` and `-DAIM_DISABLE_DLOPEN` cleanly compile out POSIX mutexes/threads and `dlopen`; `-DAIM_DISABLE_POSIX` (which implies both) also leaves out `<unistd.h>`, `<sys/stat.h>` and the POSIX feature macros, so the module is strict ISO C17 (CONVENTIONS.md, Section 1.6).
