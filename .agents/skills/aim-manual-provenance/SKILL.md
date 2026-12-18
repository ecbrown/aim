---
name: aim-manual-provenance
description: Author, verify, and publish the self-contained multiformat AsciiDoc manual, standalone per-program manuals, and GitHub Pages site (docs/) with pure ISO C17 SHA-256 provenance binding against out-of-repo assets.
---

# Multiformat Manual, Webpage, & Asset Provenance

## 1. Self-Contained, Proof-Free Structure & Webpage (`https://ecbrown.github.com/aim/`)

- The user manual (`manual/index.adoc`) is thin, self-contained, and excludes formal proof dumps (`proofs.adoc` and `transferability.adoc` remain out of the manual). Foundational proofs and derivations are referenced in [ecbrown/QTAIM](https://github.com/ecbrown/QTAIM) (`https://ericcbrown.com/QTAIM/`).
- Core chapters cover: (1) Calculus-I accessible exposition of the Selector Postulate ("the field and the field's field", side-by-side Schrödinger vs. 4c Dirac $\mathrm{H}_2^+/\mathrm{HD}^+$, underbracketed $\mathcal{L}_{\text{BO}}$ vs. $\mathcal{L}_{\text{chem}}$ Lagrangians showing what was in vs. out) and the four regimes (*Space*, *Space and Time*, *Spacetime*, *Spacetime and Time*); (2) *"What `aim` Innovates: Science, Fields, QM, Relativity, and Algorithms"* (including valid selector candidates, state-interaction $\langle\Psi_0|\hat{O}|\Psi_1\rangle$, localization/delocalization & energy-tied annulene aromaticity, Kato cusp & permitted finite-nucleus/relativistic violations, Mulliken/floating-basis emergence, and AIM-guided GASSCF active-space selection); (3) canonical *"Statement of the `aim` Definition of `BIE`"* and explicit warning on basin-integration computational cost vs. information compression/transferability; (4) warm, generous QTAIM heritage & Born–Oppenheimer continuity (noting $\mathcal{L}_{\text{BO}}$ with $\nabla\rho\cdot\mathbf{n}=0$ is right across most of organic chemistry, crediting Bader, Pendás/Oviedo, Keith, Popelier, Laidig, Srebrenik, Bedall, Cioslowski, Anderson, and Ayers, and reconciling walled-off `Keith–Bader` Stark/NMR/MC-QTAIM and `Oviedo` IQA via exact closure using constructive *"flux-corrected"* terminology); (5) AIM pathologies, rectifications, and open gaps, plus honest preface acknowledgment of how AI tools enabled iterative bug bisection across years of pencil-and-paper and Wolfram Mathematica research; (6) Bader Ch. 8-styled comprehensive Table of Symbols unifying `{Bader 1990, critic2, Multiwfn, TOPOND, aim}` (computable flag, plain-English meaning, simple example), CMake build/test target reference, CLI/Notcurses/SSH-Mosh Unicode/ASCII modes, `hosted/{aim.h,aim.c}`, WebAssembly, `.aimh5`/`.wfx`/`.json`/solid-state HDF5 & flexible `.xyz` inputs; (7) a final quantum chemistry appendix with one alphabetical section per program and standalone `build/manual/programs/aim-<slug>.{pdf,html}` guides.
- `cmake --build build --target aim_site` generates static HTML5+MathML+SVG pages into `docs/` for GitHub Pages (`https://ecbrown.github.com/aim/`).

## 2. Multiformat TeX, ConTeXt Lua Filter, & Chalkboard/TikZ Visual Discipline

- **Strict Equation Rules (`aim_check_equations` & `context-math.lua`):**
  - Display math uses `[stem]` + `++++` blocks; inline math uses `latexmath:[...]` with **zero** literal `[` or `]` characters inside (use `\lbrack` / `\rbrack` or parentheses). Never wrap equation blocks inside `ifdef::` conditionals.
  - `context-math.lua` permits **at most one `&` alignment tab per `\begin{aligned}` line**; never write multi-column `a &= b & c &= d` inside `aligned`.
- **Pedagogical Typography & Diagrams:** Pair key equations with Bader Ch. 8-inspired typography, concept hyperlinks, and TikZ / SVG chalkboard diagrams (side-on zero-flux IAS contour + field-line comparisons of Situation A vs. Situation B, molecular graphs, and interactive 3D models on the HTML site alongside crisp static projections in PDF).
- Typeset targets must succeed with `lualatex` (preferred), `xelatex`, and `pdflatex` fallback, as well as HTML5 + MathML + embedded SVG and ConTeXt. Every DocBook/HTML equation must pass pure-C17 `aim_check_equations`.

## 3. ISO C17 Provenance & Asset Hosting

- **Strict No-Stale-Values Gate:** `manual/aim_manual_gen.c` computes SHA-256 digests and extracts every numeric table value (`sum_N`, `sum_L`, 3D Space & 4D Spacetime CPs, Joint-Manifold & Classical Comparator Line metrics, explicit expectation-value labels, four-rung `H2+/HD+` comparisons against spectroscopic references, and failure rationales) live from `libaim` and verified `.aimh5` files into generated `.adoc` fragments. The optional four-code NEO comparison uses its own verified receipt and is outside 0.0.1 qualification. Hardcoding stale numbers in manual prose is forbidden.
- **Caddy HTTPS Asset Sync:** Heavy `.aimh5`, trajectory, manual PDF/HTML, and per-program guide assets stay outside git under `AIM_EXTERNAL_STORE_DIR` (`/run/media/ecbrown/crucial2t/caddy/ftp.ericcbrown.com/pub/aim/`) and must be synced and verified over `https://ftp.ericcbrown.com/pub/aim/manual/aim-manual.pdf` (`HTTP 200`).
- `ctest` target `manual_provenance_verify` runs `aim_manual_gen --verify` and fails whenever any number, digest, or table drifts out of sync with its input/output files.
