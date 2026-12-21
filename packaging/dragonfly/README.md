<!-- Copyright (C) 2026 Eric C. Brown -->

# DragonFly DPorts template

This local DPorts template describes AIM 1.0.0 from
`https://github.com/ecbrown/aim/archive/refs/tags/v1.0.0.tar.gz`. DPorts is
based on FreeBSD ports. This recipe has not been validated in DPorts and does
not claim inclusion in the public tree. The renderer must replace the checksum
placeholders before `distinfo.in` is renamed to `distinfo`.

If producing the checksum locally, stage the exact archive, run `make makesum`
and `make checksum`. Install with `make install`. The recipe selects system
OpenBLAS LP64 while keeping AIM's internal integer model at its ILP64 default.
Code uses MIT; installed text and figures use CC BY 4.0. The sample README and
`LICENSE-CONTENT.md` are installed with the two WFX examples.
