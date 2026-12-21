<!-- Copyright (C) 2026 Eric C. Brown -->

# pkgsrc package template

This local template describes AIM 1.0.0 from
`https://github.com/ecbrown/aim/archive/refs/tags/v1.0.0.tar.gz`. It is not a
submitted or published package. The renderer must replace checksum
placeholders before `distinfo.in` is renamed to `distinfo`.

To regenerate checksums locally, stage the archive and run `bmake makesum`,
then `bmake checksum`. Install with `bmake install` from its pkgsrc category.
pkgsrc does not run tests automatically; `BUILD_TARGET` omits test executables.
Code uses MIT; the installed manual and sample text and figures use CC BY 4.0.
The installed sample README and `LICENSE-CONTENT.md` identify that content
license.
