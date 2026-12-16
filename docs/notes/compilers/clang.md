# Compiler Note: Clang / AppleClang (`-std=c17`)

- **Flags:** `-std=c17 -Wall -Wextra -Wpedantic -Werror=vla -Werror -ffp-contract=off`.
- **C++17 Header Gate:** Tested cleanly with `clang -x c++ -std=c++17 -fsyntax-only -Wall -Wextra -Wpedantic -Werror`.
- **Sanitizers & Coverage:** Preferred for `AIM_ENABLE_SANITIZERS=ON` (`-fsanitize=address,undefined`) and `AIM_ENABLE_COVERAGE=ON` (`-fprofile-instr-generate -fcoverage-mapping`).
- **Preferred Compiler on BSD & QC Queues:** Use `CC=clang` when available (FreeBSD, OpenBSD, macOS, WSL2, Linux).
