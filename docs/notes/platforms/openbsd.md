# Platform Note: OpenBSD 7.9 (`aim_openbsd`)

- **VM Endpoint:** the address in `AIM_VM_OPENBSD_IP` (KVM/QEMU, 4 vCPU, 8 GiB RAM, 100 GiB disk).
- **Toolchain:** Base `clang` / `clang++`, CMake + Ninja (`/usr/local/bin`), W^X / strict malloc hardening. No GCC/GFortran required for core `libaim` (pure C17 + Tier 3 internal mathlib).
- **QC Build Queue Policy:** Serialized `--jobs 1` with `CC=clang`; Pure-C `libaim` + `.wfx`/`.json` + `aim.wasm` + `mcp`/`serve` build cleanly without HDF5 when absent.
