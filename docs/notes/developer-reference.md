# Developing AIM

AIM is an ISO C17 library with a command-line frontend and a generated single-file hosted distribution. The numerical and scientific conventions are in [CONVENTIONS.md](../../CONVENTIONS.md). Build and verification procedures are in [AGENTS.md](../../AGENTS.md).

## Build, browse and edit the source

Use an out-of-source development build with a CMake compilation database.

```sh
cmake -S . -B build-dev -G Ninja \
  -DCMAKE_BUILD_TYPE=RelWithDebInfo \
  -DCMAKE_EXPORT_COMPILE_COMMANDS=ON -DAIM_ENABLE_HDF5=ON
cmake --build build-dev --target aim_cli aim_static aim_hosted_bundle --parallel 8
```

The database is `build-dev/compile_commands.json`. The repository's Emacs directory-local settings point Eglot at this directory. For another editor, configure clangd with `--compile-commands-dir=build-dev`.

Generate a native Emacs `TAGS` index and, when GNU GLOBAL and Universal Ctags are installed, the GLOBAL databases.

```sh
cmake --build build-dev --target aim_tags
cmake --build build-dev --target aim_gtags
global -x aim_ctx_create
global -x aim_scene_build
```

The GLOBAL target uses the `new-ctags` parser and excludes build directories and private handoff files. `TAGS`, `GTAGS`, `GRTAGS`, `GPATH` and the compilation database are local generated files. Refresh them after switching revisions; their contents follow the checked-out source.

## Verification

The normal build compiles both the modular and hosted libraries. Use the CTest labels to select a bounded test set. The local wrapper applies each case's designated AIM or BLAS thread pool and schedules one case at a time by default.

```sh
cmake --build build-dev --parallel 8
AIM_CTEST_JOBS=1 tools/run_ctest.sh build-dev \
  -R '^(c_conventions|c_lint|c_etags|c_header_cxx17(_hosted)?|c_version(_hosted)?)$' \
  --output-on-failure
AIM_CTEST_JOBS=1 tools/run_ctest.sh build-dev -L quick --output-on-failure
```

Use the project's [test harness](../../.agents/skills/aim-verification-harness/SKILL.md) for focused numerical controls, compiler checks and larger campaigns. The tests select symmetry automatically except small deliberate parity checks and symmetry diagnostics.

## Install and embed

```sh
cmake --install build-dev --prefix "$HOME/.local"
"$HOME/.local/bin/aim" --version
```

Applications can use `find_package(aim 1.1.1 EXACT CONFIG REQUIRED)` followed by `target_link_libraries(my_program PRIVATE aim::aim)` or `aim::aim_static`. The hosted pair is installed at `share/aim/hosted/` within the chosen prefix. For package creation and native distribution metadata, see the [distribution recipes](../../packaging/README.md).

For a plain C build using the installed shared library, `pkg-config --cflags --libs aim` reports the include path, public ABI definitions and link flags. The exported CMake static target carries its configured provider dependencies.

Two WFX inputs are installed at `share/aim/examples/h2o.wfx` and `share/aim/examples/c4h4.wfx`. The installed example README contains their provenance and automatic-symmetry commands for running AIM on both files. Use `man aim`, `man 3 aim`, and `info aim` for the command-line and library references when they are installed.
