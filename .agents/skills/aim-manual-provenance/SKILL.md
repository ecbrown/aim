---
name: aim-manual-provenance
description: Author, verify, and publish the self-contained multiformat AsciiDoc manual, standalone per-program manuals, and GitHub Pages site (docs/) with pure ISO C17 SHA-256 provenance binding against out-of-repo assets.
---

# Multiformat Manual, Webpage, & Asset Provenance

## 1. Self-Contained, Proof-Free Structure & Webpage (`https://ecbrown.github.com/aim/`)

- The user manual (`manual/index.adoc`) is thin, self-contained, and excludes formal proof dumps (`proofs.adoc` and `transferability.adoc` remain out of the manual). Foundational proofs and derivations are referenced in [ecbrown/QTAIM](https://github.com/ecbrown/QTAIM) (`https://ericcbrown.com/QTAIM/`).
- Core chapters cover: (1) minimal derivation of $\nabla J^0 \cdot \mathbf{n} = 0$ and the four regimes (*Space*, *Space and Time*, *Spacetime*, *Spacetime and Time*); (2) dedicated *"What `aim` Innovates: Science, Fields, QM, Relativity, and Algorithms"* section; (3) canonical *"Statement of the `aim` Definition of `IQA`"* (3D punctured-Maxwell and 4c Dirac–Coulomb–Gaunt–Breit); (4) warm QTAIM heritage & Born–Oppenheimer continuity crediting Bader and the community alongside what `aim` refuses (e.g., atomic response partitioning); (5) AIM pathologies, rectifications, and open gaps; (6) pure-C17 CLI, `hosted/{aim.h,aim.c}`, seed-`.wfx` computation driving (`aim compute`), 3 containers, `Notcurses`/cockpit, BSD VMs, `aim mcp`, `aim serve` (HTTP/CGI), and `AIM_QC_<PROG>`; (7) alphabetical appendices `A1..A58` plus standalone `build/manual/programs/aim-<slug>.{pdf,html}` guides.
- `cmake --build build --target aim_site` generates static HTML5+MathML+SVG pages into `docs/` for GitHub Pages (`https://ecbrown.github.com/aim/`).

## 2. Pure ISO C17 Multiformat TeX & Equation Discipline

- Display math uses `[stem]` + `++++` blocks; inline math uses `latexmath:[...]` with zero literal `]` characters inside (`\lbrack` / `\rbrack`). Never wrap equation blocks inside `ifdef::` conditionals.
- Typeset targets must succeed with `lualatex` (preferred), `xelatex`, and `pdflatex` fallback, as well as HTML5 + MathML + embedded SVG and ConTeXt. Every DocBook/HTML equation must pass pure-C17 `aim_check_equations`.

## 3. ISO C17 Provenance & Asset Hosting

- `manual/aim_manual_gen.c` computes SHA-256 digests and extracts exact metrics (`sum_N`, `sum_L`, CPs, Euler characteristic, `E_IQA`, failure rationales) directly from verified `.aimh5` files via `libaim` into generated `.adoc` fragments.
- Heavy `.aimh5`, trajectory, and figure assets stay outside git under `AIM_EXTERNAL_STORE_DIR` (`/run/media/ecbrown/crucial2t/caddy/ftp.ericcbrown.com/pub/aim/`) and resolve over HTTPS via `AIM_ASSET_BASE_URL` (`https://ftp.ericcbrown.com/pub/aim`).
- `ctest` target `manual_provenance_verify` runs `aim_manual_gen --verify` and fails whenever any number, digest, or table drifts out of sync with its input/output files.