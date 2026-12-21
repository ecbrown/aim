# Run a quantum chemistry test suite with AIM

These integration workflows are previews in the 0.0.2 core release; host qualification comes after the core releases: ChronusQ first, then LSDalton, the other hosts later.

Contributions can independently improve the host's WFX interoperability, its AIM-H5 binary export, or its optional in-process AIM integration. Keep host changes and corresponding documentation in the host repository, and AIM core changes in the AIM repository. Preserve each project's license and notices and record the exact revisions and tests for each deliverable as specified in [HOST_SYNC_SPEC.md](../HOST_SYNC_SPEC.md#independent-host-deliverables).

Pick a row, copy its two commands, and run them from a terminal. Use a fresh directory and a regular user account. Git, CMake, HDF5 development files, and a C compiler are needed. Each host may also need its usual compilers and libraries. Install those from the listed upstream instructions. The runner clones the corresponding `ecbrown` host fork with full Git history, checks out its `aim` branch, and records both Git revisions. You need a forge account only when sending back a patch.

| Host | Copy these commands | Host prerequisites and native test entry point |
| --- | --- | --- |
| DIRAC | `git clone -b aim-dirac https://github.com/ecbrown/aim.git aim-dirac`<br>`cd aim-dirac && sh tools/qc_contributor.sh dirac --jobs 4` | Fortran and C++. Runs DIRAC’s CTest suite. [DIRAC build instructions](https://diracprogram.org/doc/master/installation/index.html) |
| ChronusQ | `git clone -b aim-chronusq https://github.com/ecbrown/aim.git aim-chronusq`<br>`cd aim-chronusq && sh tools/qc_contributor.sh chronusq --jobs 4` | C++, a supported math library and the ChronusQ build dependencies. Runs CTest for the default non-MPI build. [ChronusQ build instructions](https://github.com/xsligroup/chronusq_public#readme) |
| openLOWDIN | `git clone -b aim-openlowdin https://github.com/ecbrown/aim.git aim-openlowdin`<br>`cd aim-openlowdin && sh tools/qc_contributor.sh openlowdin --jobs 4` | Fortran, Make, Python 3 with NumPy, the upstream basis and data files, and BLAS/LAPACK. Runs the native reference checks under `test/`. [openLOWDIN build instructions](https://github.com/efposadac/openLOWDIN#readme) |
| BAGEL | `git clone -b aim-bagel https://github.com/ecbrown/aim.git aim-bagel`<br>`cd aim-bagel && sh tools/qc_contributor.sh bagel --jobs 4` | MPI compiler wrappers, Boost, Autotools and the matching BLAS/LAPACK. Runs the upstream `TestSuite`. [BAGEL build instructions](https://github.com/nubakery/bagel/blob/master/README) |
| PyBERTHA | `git clone -b aim-pybertha https://github.com/ecbrown/aim.git aim-pybertha`<br>`cd aim-pybertha && sh tools/qc_contributor.sh pybertha --jobs 4` | Python with NumPy and SciPy, plus your compatible BERTHA runtime. Set `AIM_PYBERTHA_RUNTIME_DIR` to the directory containing `bertha_wrapper.so`. The branch provides module tests and native water driver checks. Additional embedding and real-time examples have their own inputs and dependencies. [PyBERTHA setup](https://github.com/bertha-4c-dks/pybertha#readme) |
| PySCF | `git clone -b aim-pyscf https://github.com/ecbrown/aim.git aim-pyscf`<br>`cd aim-pyscf && sh tools/qc_contributor.sh pyscf --jobs 4` | PySCF's compiled dependencies and a Python environment with its test requirements and `pytest`. Set `AIM_PYSCF_PYTHON` to that environment's Python if needed. Uses PySCF's normal pytest selection. [PySCF build instructions](https://pyscf.org/install.html) |
| MADNESS | `git clone -b aim-madness https://github.com/ecbrown/aim.git aim-madness`<br>`cd aim-madness && sh tools/qc_contributor.sh madness --jobs 4` | C++, MPI and MADNESS's math dependencies. Runs CTest for the configured build. [MADNESS build instructions](https://github.com/m-a-d-n-e-s-s/madness/blob/master/INSTALL.md) |
| QCMaquis | `git clone -b aim-qcmaquis https://github.com/ecbrown/aim.git aim-qcmaquis`<br>`cd aim-qcmaquis && sh tools/qc_contributor.sh qcmaquis --jobs 4` | C++, Fortran, Boost, HDF5 and LP64 LAPACK for this build. Runs CTest with `QCMAQUIS_TESTS=ON`. [QCMaquis build instructions](https://github.com/qcscine/qcmaquis#readme) |
| ElemCo.jl | `git clone -b aim-elemco https://github.com/ecbrown/aim.git aim-elemco`<br>`cd aim-elemco && sh tools/qc_contributor.sh elemco --jobs 4` | Julia on `PATH`. The runner instantiates the project and calls `Pkg.test()`. [ElemCo setup](https://elem.co.il/) |
| LSDalton | `git clone -b aim-lsdalton https://github.com/ecbrown/aim.git aim-lsdalton`<br>`cd aim-lsdalton && sh tools/qc_contributor.sh lsdalton --jobs 4` | Fortran, C++, Python 3 and LSDalton's math dependencies. Runs CTest with large tests enabled. [LSDalton build instructions](https://gitlab.com/dalton/lsdalton#building-lsdalton) |
| Elk | `git clone -b aim-elk https://github.com/ecbrown/aim.git aim-elk`<br>`cd aim-elk && sh tools/qc_contributor.sh elk --jobs 4` | GNU Fortran with MPI wrappers, OpenBLAS, LAPACK and FFTW. Runs Elk's standard native suite and retains each log. Libxc and additional MPI variants have separate prerequisites. [Elk getting started](https://elk.sourceforge.io/) |
| Quantum ESPRESSO | `git clone -b aim-quantum-espresso https://github.com/ecbrown/aim.git aim-quantum-espresso`<br>`cd aim-quantum-espresso && sh tools/qc_contributor.sh quantum-espresso --jobs 4` | Fortran, MPI, BLAS/LAPACK, FFTW and the configured test assets. Runs the CTest suite for the configured modules. [Quantum ESPRESSO configuration and tests](https://gitlab.com/QEF/q-e/-/tree/develop/test-suite) |
| CP2K | `git clone -b aim-cp2k https://github.com/ecbrown/aim.git aim-cp2k`<br>`cd aim-cp2k && sh tools/qc_contributor.sh cp2k --jobs 4` | Fortran, C++, Python 3, DBCSR, BLAS/LAPACK and FFTW. Uses CP2K's native regression runner with the non-MPI executable. [CP2K build instructions](https://github.com/cp2k/cp2k/blob/master/INSTALL.md) |

Change `--jobs 4` to control build parallelism. Tests run one case at a time. Set `AIM_QC_THREADS=4` before the command to request four workers inside each case where the host honors it. The runner leaves the clone at the revision it fetched. Run the same command again after changing a file. To work from an existing host checkout, set `AIM_QC_SOURCE=/absolute/path/to/host`. To download the host source and stop before building, replace `--jobs 4` with `--prepare`.

On Gitea, sign in and use the same AIM branch and host slug. To clone both projects through your Gitea SSH access, use the commands below. Replace `aim-dirac` and `dirac` with the branch and slug from the table for any other host, and `<gitea-ssh>` with the `user@host` part of the SSH clone address that the Gitea page shows. [Gitea AIM repository](https://git.ericcbrown.com/ecbrown/aim)

```sh
git clone -b aim-dirac <gitea-ssh>:ecbrown/aim.git aim-dirac
cd aim-dirac
AIM_QC_GIT_BASE_URL=<gitea-ssh>:ecbrown sh tools/qc_contributor.sh dirac --jobs 4
```

## Read the results

The last line prints a `build-qc-HOST/run.XXXXXXXX/` directory. Open `qc_test_output.log` for failed test names, `qc_host_report.json` for the run status, and `revisions.txt` for the exact source commits. `aim-configure.log`, `aim-build.log`, and `host.log` show failures before the tests start. CTest runners also save JUnit results when supported. Full native suite results depend on which optional features and tests the host build enables.

A passing native test establishes the host's reference result. To check AIM on that state, enable its WFX or AIM-H5 exporter in the test input as described in the [host guide](https://ecbrown.github.io/aim/). Then run the following with your host and export path. Give each state a separate export and retain its native input and output.

```sh
sh tools/qc_contributor.sh dirac --replay /absolute/path/to/state.wfx
```

Open `result.json` and `result-audit.log` in the new receipt. The audit line ends with `status=passed`, `status=partial` or `status=failed`: `partial` means nothing failed but an item is unresolved or unavailable, and the items are named after `unresolved=` (a host energy term AIM does not evaluate, such as the exchange-correlation energy of a Kohn-Sham state; a one-electron operator such as X2C; a two-electron approximation the export declares, such as density fitting; an absent manifest; or no energy closure); only `failed` exits non-zero. Match the root, spin, symmetry and operator to the native result. For a supported observable, record the native value, the independently evaluated AIM molecular value, and the sum of the AIM regional terms. A native pass with no export is a coverage gap for AIM. A valid density export can support topology while an energy or other pair observable still needs the matching 2-RDM and operator data. See the [closure procedure](../HOST_SYNC_SPEC.md).

An agent can do a local scalar state replay through `aim mcp`. Call `aim_list_states` on the export, then `aim_select_state` with the archived state ID or the native root, index base, and symmetry. Pass the same identity and requested density kind to `aim_run`. The result identifies the AIM-H5 file and the JSON receipt. Compare each reported residual and its qualification status. The public AIM zoo provides its inputs and receipts through the [test manifest](https://ftp.ericcbrown.com/pub/aim/latest/zoo/aim/tests/manifest.json).

## Use the export in another analyzer

For a standard molecular WFX, pass the export straight from the solver to your analyzer. For example, critic2 accepts the following commands in its input file.

```text
molecule elemco-h2.wfx
load elemco-h2.wfx
auto
```

This was checked on the ElemCo.jl H₂ DF-HF export. critic2 found two attractors and one bond critical point. Multiwfn opened the same file and reported two electrons in a restricted closed-shell determinant. AIMAll documents WFX input. Choose a grid format for the receiving program when the source is a native periodic density, and preserve the original state and metadata alongside the export. [critic2 input manual](https://aoterodelaroza.github.io/critic2/manual/fields/) · [Multiwfn](https://doi.org/10.1063/5.0216272) · [AIMAll input manual](https://www.aim.tkgristmill.com/readme.html)

## Send back a test or a fix

1. Fork [ecbrown/aim](https://github.com/ecbrown/aim). In the clone from the table, run `git switch -c fix/host-case-name` and commit your change. Push that branch to your fork and open a pull request against `ecbrown/aim:aim-HOST`, replacing `HOST` with the slug in the table.
2. For a host exporter or test fix, fork the corresponding `ecbrown` host repository instead. Base your change on its `aim` branch and target that branch in your pull request. Link the AIM and host pull requests if both are needed.
3. In the pull request or [AIM issue](https://github.com/ecbrown/aim/issues), paste the command, both commits, the first failing case, and the expected and observed results. State whether it fails in the host test, export, or AIM replay. Include the smallest shareable input and relevant log excerpt. Keep checkpoints and large outputs out of Git. A verified change can then be merged into the integration branch and promoted to AIM `master`.

If you are handing this to an agent, give it this instruction with the host command above. “Run the contributor suite, save its receipt, and reproduce the first failure. Tell me the exact case, command, and source revisions. Prepare the smallest fix on a new branch and show me the test evidence.”

The same focused AIM checks run on each forge when a runner is available. To reproduce a forge check locally, use `sh tools/run_forge_checks.sh`. The JUnit result is `build-forge/forge-checks.xml`. These checks cover modular and hosted C code. The native host suite and the scientific closure receipt use the host commands above.
