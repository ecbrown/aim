# Platform Note: NetBSD 10.2 (`aim_netbsd`)

- **VM Endpoint:** `192.168.122.203` (KVM/QEMU, 4 vCPU, 8 GiB RAM, 100 GiB disk).
- **Toolchain:** `gcc` / `g++` + `pkgsrc` (`/usr/pkg/bin/{cmake,ninja,git}`).
- **CMAKE_PREFIX_PATH:** Automatically includes `/usr/pkg` in `CMakeLists.txt`.
- **Caveats:** Ensure `_POSIX_C_SOURCE=200809L` visibility and `ctype.h` unsigned char casts (NetBSD headers flag signed `char` subscripts sharply).
