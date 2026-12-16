# Platform Note: Windows WSL2 Ubuntu-24.04 (`nuc`)

- **Host:** `ecbrown@100.99.253.117` (Tailscale; x86_64 WSL2 `Ubuntu-24.04`, 954 GiB root volume; native Win32 excluded from Notcurses UI parity).
- **Toolchain:** `clang` / `clang++`, `gcc` / `g++`, `gfortran`, `cmake`, `ninja-build`, `pkg-config`, `libhdf5-dev`, `libopenblas-dev`, `liblapack-dev`.
- **SSH Invocation & Lifetime Note:** Quote-safe stdin heredoc invocation (`wsl -d Ubuntu-24.04 -- bash -s`) avoids Windows OpenSSH quote stripping; keep a live client session open while detached WSL2 QC build queues execute so `wsl.exe` does not auto-suspend idle instances.
- **QC Build Queue Policy:** `-DCMAKE_BUILD_TYPE=RelWithDebInfo --jobs 4` with `CC=clang`.
- **Retired Host Note:** `mini` (`100.64.4.22`) is out-of-service / excluded from active CI queues.
