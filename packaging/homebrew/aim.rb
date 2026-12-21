# Copyright (C) 2026 Eric C. Brown

class Aim < Formula
  desc "Atoms in Molecules topology and basin analysis in C17"
  homepage "https://ericcbrown.com/aim/"
  url "https://github.com/ecbrown/aim/archive/refs/tags/v1.0.0.tar.gz"
  # The v1.0.0 source archive is not available yet. Replace this marker with
  # the SHA-256 digest of the exact archive after the release tag is published.
  sha256 "@SOURCE_SHA256@"
  license all_of: ["MIT", "CC-BY-4.0"]

  depends_on macos: :sonoma
  depends_on "cmake" => :build
  depends_on "texinfo" => :build
  depends_on "hdf5"

  def install
    cmake_args = std_cmake_args + [
      "-DCMAKE_C_COMPILER=/usr/bin/clang",
      "-DCMAKE_OSX_DEPLOYMENT_TARGET=13.3",
      "-DAIM_ENABLE_HDF5=ON",
      "-DAIM_ENABLE_MANUAL=OFF",
      "-DAIM_ENABLE_OPENMP=OFF",
      "-DAIM_USE_SYSTEM_BLAS=ON",
      "-DAIM_PREFER_MKL=OFF",
      "-DAIM_ENABLE_WASM=OFF",
      "-DAIM_USE_CCACHE=OFF",
      "-DAIM_ACCELERATE_NEW_LAPACK=ON",
    ]

    system "cmake", "-S", ".", "-B", "build", *cmake_args
    system "cmake", "--build", "build", "--parallel", "--target",
           "aim_cli", "aim_static", "aim_hosted_bundle"
    system "cmake", "--install", "build"
  end

  test do
    version_report = shell_output("#{bin}/aim --version")
    assert_match "1.0.0", version_report
    assert_match "hdf5=1", version_report
  end
end
