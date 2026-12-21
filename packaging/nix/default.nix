# Copyright (C) 2026 Eric C. Brown

{ lib
, stdenv
, cmake
, ninja
, texinfo
, hdf5
, openblas
, src ? null
}:

let
  localSource = lib.cleanSourceWith {
    src = ../..;
    filter = path: type:
      let
        name = baseNameOf (toString path);
      in
      lib.cleanSourceFilter path type
      && !(type == "directory" && (
        name == ".git"
        || name == "upload"
        || name == "build"
        || name == "result"
        || lib.hasPrefix "build-" name
      ));
  };
in
stdenv.mkDerivation {
  pname = "aim";
  version = "1.0.0";
  src = if src == null then localSource else src;

  nativeBuildInputs = [ cmake ninja texinfo ];
  buildInputs = [ hdf5 openblas ];

  cmakeBuildType = "Release";
  cmakeFlags = [
    "-DCMAKE_C_STANDARD=17"
    "-DAIM_USE_CCACHE=OFF"
    "-DAIM_ISO_ONLY=OFF"
    "-DAIM_ENABLE_HDF5=ON"
    "-DAIM_USE_SYSTEM_BLAS=ON"
    "-DAIM_PREFER_MKL=OFF"
    "-DAIM_BLAS_INT=AUTO"
    "-DAIM_ENABLE_OPENMP=ON"
    "-DAIM_FETCH_LAPACK=OFF"
    "-DAIM_ENABLE_MANUAL=OFF"
    "-DAIM_ENABLE_NOTCURSES=OFF"
    "-DAIM_ENABLE_WASM=OFF"
    "-DAIM_ENABLE_GTAGS=OFF"
    "-DAIM_QC_ALL=OFF"
  ];

  # Build installed products only; the normal CMake ALL target also builds
  # the large test-program collection.
  buildFlags = [ "aim_cli" "aim_static" "aim_hosted_bundle" ];
  doCheck = false;

  meta = {
    description = "Atoms in Molecules topology and zero-flux basin integration";
    homepage = "https://ecbrown.github.io/aim/";
    license = with lib.licenses; [ mit cc-by-40 ];
    platforms = lib.platforms.unix;
  };
}
