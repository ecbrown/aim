# Platform Note: Windows WSL2 Ubuntu-24.04

- **Host:** a Windows machine reached over SSH (x86_64 WSL2 `Ubuntu-24.04`; native Win32 excluded from Notcurses UI parity).
- **Toolchain:** `clang` / `clang++`, `gcc` / `g++`, `gfortran`, `cmake`, `ninja-build`, `pkg-config`, `libhdf5-dev`, `libopenblas-dev`, `liblapack-dev`.
- **SSH Invocation & Lifetime Note:** Quote-safe stdin heredoc invocation (`wsl -d Ubuntu-24.04 -- bash -s`) avoids Windows OpenSSH quote stripping; keep a live client session open while detached WSL2 QC build queues execute so `wsl.exe` does not auto-suspend idle instances.
- **QC Build Queue Policy:** `-DCMAKE_BUILD_TYPE=RelWithDebInfo --jobs 4` with `CC=clang`.
