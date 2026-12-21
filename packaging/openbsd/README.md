<!-- Copyright (C) 2026 Eric C. Brown -->

# OpenBSD port template

This local template describes AIM 1.0.0 from
`https://github.com/ecbrown/aim/archive/refs/tags/v1.0.0.tar.gz`. It is not a
submitted or published port. The renderer must replace the checksum
placeholders before `distinfo.in` is renamed to `distinfo`.

To regenerate checksums locally, stage the archive and run `make makesum`, then
`make checksum`. Install with `make install`. Before submission, validate the
port and regenerate `pkg/PLIST` with `make update-plist` on OpenBSD.

The C library and hosted sources use MIT. Text and figures use CC BY 4.0; the
installed sample README and `LICENSE-CONTENT.md` identify that license.
