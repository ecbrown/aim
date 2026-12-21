<!-- Copyright (C) 2026 Eric C. Brown -->

# Ravenports source template

This is an unvalidated Ravenports source template for AIM 1.0.0 at
`https://github.com/ecbrown/aim/archive/refs/tags/v1.0.0.tar.gz`. It does not
claim inclusion in Ravenports. The renderer must replace checksum placeholders
before `distinfo.in` is renamed to `distinfo`.

To regenerate checksums locally, place the files in the ravensource port
directory and run `ravenadm dev distinfo`. No `TEST_TARGET` is specified, so
the Ravenports test phase is not activated by this recipe.

Code uses MIT; installed text and figures use Creative Commons Attribution
4.0. The sample README and `LICENSE-CONTENT.md` are installed beside the two
WFX examples.
