---
name: aim-manual-provenance
description: Author, verify, and publish the self-contained multiformat AsciiDoc manual and standalone per-program manuals with ISO C17 SHA-256 provenance binding against out-of-repo assets.
---

# Multiformat Manual & Asset Provenance

## 1. Self-Contained, Proof-Free Structure

- The user manual (`manual/index.adoc`) is thin, self-contained, and does not embed heavy Lean/formal proof dumps (`proofs.adoc` and `transferability.adoc` remain out of the manual build). Formal proofs and full derivations are referenced in [ecbrown/QTAIM](https://github.com/ecbrown/QTAIM) and [ericcbrown.com/QTAIM/](https://ericcbrown.com/QTAIM/).
- Core chapters cover: (1) minimal derivation of $J^0 \cdot \mathbf{n} = 0$ and the four spacetime regimes (*Space*, *Space and Time*, *Spacetime*, *Spacetime and Time*); (2) departures from Bader's improper action declaration; (3) AIM pathologies, library rectifications, and open gaps; (4) CLI, `.aimh5`, postprocessing, CMake toggles, and C ABI; (5) alphabetical appendices `A1..A58` by quantum chemistry program, plus standalone `build/manual/programs/aim-<slug>.{pdf,html}` guides.

## 2. Multiformat TeX & Equation Discipline

- Display math uses `[stem]` + `++++` blocks; inline math uses `latexmath:[...]` with **zero literal `]` characters inside** (use `\lbrack` / `\rbrack`). Never wrap equation blocks inside `ifdef::` conditionals.
- Typeset targets must succeed with `lualatex` (preferred), `xelatex`, and `pdflatex` fallback, as well as HTML5 + MathML + embedded SVG and ConTeXt. Every DocBook/HTML equation must pass `manual/check_equations.py`.

## 3. ISO C17 Provenance & Asset Hosting

- `manual/aim_manual_gen.c` computes SHA-256 digests and extracts exact metrics (`sum_N`, `sum_L`, CPs, Euler characteristic, `E_IQA`, failure rationales) directly from verified `.aimh5` files via `libaim` into generated `.adoc` fragments.
- Heavy `.aimh5`, trajectory, and figure assets stay outside git under `AIM_EXTERNAL_STORE_DIR` (`/run/media/ecbrown/crucial2t/caddy/ftp.ericcbrown.com/pub/aim/`) and resolve over HTTPS via `AIM_ASSET_BASE_URL` (`https://ftp.ericcbrown.com/pub/aim`).
- `ctest` target `manual_provenance_verify` runs `aim_manual_gen --verify` and fails whenever any number, digest, or table drifts out of sync with its input/output files.
