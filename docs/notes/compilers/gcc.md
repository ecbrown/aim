# Compiler Note: GCC (`-std=c17`)

- **Flags:** `-std=c17 -Wall -Wextra -Wpedantic -Werror=vla -Werror -ffp-contract=off -fopenmp`.
- **Hosted TU Parity:** Single-file `hosted/aim.c` exceeds 47k lines; `-O2` takes longer under heavy CPU load than modular `aim`, so keep `build-dev` isolated from live campaigns during development.
- **NetBSD / DragonFly BSD:** Default system compiler (`gcc`/`g++`). Strictly avoid GCC nested-function extensions or GNU variadic array extensions.
