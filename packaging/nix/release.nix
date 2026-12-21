# Copyright (C) 2026 Eric C. Brown

{ pkgs ? import <nixpkgs> {} }:

pkgs.callPackage ./default.nix {
  src = pkgs.fetchurl {
    url = "https://github.com/ecbrown/aim/archive/refs/tags/v1.0.0.tar.gz";
    hash = "@SOURCE_SHA256_SRI@";
  };
}
