# Platform Note: DragonFly BSD 6.4 (`aim_dragonflybsd`)

- **VM Endpoint:** `192.168.122.204` (KVM/QEMU, 4 vCPU, 8 GiB RAM, 100 GiB disk).
- **Toolchain:** Base `gcc` / `g++`, `dports` `/usr/local/bin/{cmake,ninja,git}`, hammer2 filesystem.
- **QC Build Queue Policy:** Serialized `--jobs 1`. Avoids Linux-specific `dlvsym`/GNU extensions; strictly pure ISO C17 (`-std=c17 -Werror=vla`).
