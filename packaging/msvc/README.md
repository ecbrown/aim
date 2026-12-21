<!-- Copyright (C) 2026 Eric C. Brown -->
# Microsoft Visual C++ (MSVC)

Build the native Windows x64 C17 library, command-line program, headers, hosted pair, reference pages and example inputs using Visual Studio 2022 or its Build Tools with the C++ desktop workload. The commands below run in a Visual Studio Developer PowerShell. Use CMake 3.20 or newer and an x64 HDF5 development prefix built for the same MSVC C runtime.

```powershell
$aimHdf5 = 'C:/path/to/hdf5-static'
$aimPrefix = 'C:/aim-install'
cmake -S . -B build-msvc -G 'Visual Studio 17 2022' -A x64 `
  -DAIM_ENABLE_HDF5=ON -DHDF5_USE_STATIC_LIBRARIES=ON `
  "-DHDF5_ROOT=$aimHdf5" -DAIM_ENABLE_MANUAL=OFF `
  -DAIM_ENABLE_OPENMP=OFF -DAIM_USE_SYSTEM_BLAS=OFF
cmake --build build-msvc --config RelWithDebInfo `
  --target aim_cli aim_static aim_hosted_bundle --parallel 8
cmake --install build-msvc --config RelWithDebInfo --prefix $aimPrefix
& "$aimPrefix/bin/aim.exe" --version
```

The installed `bin` directory contains `aim.exe` and `aim.dll` together. The static library and CMake package are in `lib`, the public headers in `include`, and the hosted source in `share/aim/hosted`. Keep the installed tree together when moving it. For a binary package with a static HDF5 development dependency, preserve the complete compatible HDF5 prefix under `lib/aim/hdf5-static/`, including the original config, headers and library files and the HDF5 license notices. A bundled static zlib development prefix belongs in `lib/aim/hdf5-static/deps/zlib/`. For a separate HDF5 installation that requires zlib, set `-DZLIB_ROOT` to the compatible zlib prefix when configuring AIM. Install the appropriate Visual C++ runtime for the compiler used to build the package.

Run the included examples:

```powershell
$aimExamples = "$aimPrefix/share/aim/examples"
& "$aimPrefix/bin/aim.exe" run "$aimExamples/h2o.wfx" --h5 h2o.aimh5 --json h2o.json --bie off --symmetry auto
& "$aimPrefix/bin/aim.exe" verify --audit h2o.aimh5
& "$aimPrefix/bin/aim.exe" scene "$aimExamples/c4h4.wfx" --df exact --format svg --out c4h4.svg
```

The commands above use AIM's internal linear algebra for a build without an external BLAS provider. A compatible system BLAS/LAPACK installation can instead be selected using the documented CMake options. A WFX-only build can set `-DAIM_ENABLE_HDF5=OFF`; its version report identifies the missing HDF5 storage support and the HDF5 output examples require an enabled build. The scientific CTest suite is a separate, explicit verification step.
