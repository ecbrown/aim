<!-- Copyright (C) 2026 Eric C. Brown -->

# Fink packaging status

`aim.info` is scoped to Fink's `13.0` distribution and sets a macOS 13.3
deployment target because AIM uses Accelerate's typed LAPACK interface, which
requires macOS 13.3 or newer.

Fink's published status says macOS 10.15 and earlier releases are fully
supported, while support for macOS 11 through 13 is work in progress in the
main source branch. It does not list macOS 14 or later. This recipe therefore
targets the Fink source branch on macOS 13.3 or newer; it is not a claim that
the current Fink stable distribution supports AIM. See the [Fink status and
news](https://www.finkproject.org/) for the current distribution status.

The GitHub archive URL currently returns 404 because the `v1.0.0` source
archive is not published yet. Replace `@SOURCE_MD5@` with the MD5 digest Fink
requires for that exact archive before using this package description.
