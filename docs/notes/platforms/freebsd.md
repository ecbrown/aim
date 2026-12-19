# Platform Note: FreeBSD 15.2 (`aim_freebsd`)

- **VM Endpoint:** the address in `AIM_VM_FREEBSD_IP` (KVM/QEMU, 4 vCPU, 8 GiB RAM, 100 GiB disk).
- **Toolchain:** Base `clang` / `clang++`, CMake + Ninja (`/usr/local/bin`), `pkg` ports, OpenMP (`libomp` when installed).
- **CMAKE_PREFIX_PATH:** Automatically includes `/usr/local` in `CMakeLists.txt`.
- **QC Build Queue Policy:** Serialized `--jobs 1`, preferring `CC=clang`. Fallback cleanly when HDF5/Notcurses ports are absent.
