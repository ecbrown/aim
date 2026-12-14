# The AIM proof standard, version 1.5 (adopted by the maintainer, 2026-12-11)

A versioned set of definitions and theorem statements that anyone can check, or dispute line by line.

## Rules

1. Never say "AIM is proven in Lean". Say which statement, under which assumptions.
2. The maintainer reads and approves every **headline statement** and every definition it rests on. Proofs need no
   reading; Lean checks them. All other statements are **supporting**: they may reach reviewed, are never cited on the
   site on their own, and become headline only by being marked so and then approved.
3. Every claim carries one label: **proved** (a statement here, checked by Lean), **computed** (numbers with their
   provenance), **tested** (code behaviour against independent references), or **chosen** (definitions, conventions,
   postulates).
4. No `sorry`, `admit`, added `axiom` or `native_decide`. An automatic check fails the build otherwise.
5. One command reproduces everything from the pinned toolchain and library versions, except headlines of the optional
   build, which its own script reproduces. Lean never gates the C library.

## Approval

- `STATEMENTS.md` lists the headline statements first, then the supporting ones: plain words beside the Lean statement,
  its assumptions, what it does not show, ours or theirs, and its approval state.
- Headline statements are the ones the site would cite, kept few enough to be read in one sitting (10 to 80, spanning the non-relativistic, relativistic Dirac–Maxwell, multivector, and certification spine).
- An approval is recorded against a hash of the statement and the definitions it uses. If either changes, the approval
  lapses and the check says so.
- States: proposed (written, not reviewed), reviewed (independent review passed), approved (maintainer), disputed.
- Only approved headline statements may be cited on the site as proved.
- A headline statement may live in the optional build. Its approval is recorded against its hash and that build's last
  passing run (build and replay). If any input to that run changes, the approval lapses, and the check says so until a
  new run passes.

## Versioning

The standard carries its own version. Adding a statement is a minor change; changing or withdrawing an approved
statement is a major change and is listed with the reason. Toolchain and library upgrades must reproduce every
approved statement unchanged.

## Attribution

Upstream results stay theirs, under their licences. The ledger (`LEDGER.md`) records what each of our results uses.

## History

- 1.5 (2026-12-11): raise the headline statement range to 10-80, so that every statement the site cites as proved can be a
  headline (maintainer: "approve all", choosing a cap of 80 over keeping 40).
- 1.4 on the 1.11 line (2026-12-11): this version taken whole from the 2.0 line by the maintainer's decision ("40"),
  so that four selector headlines (15 to 18) fit; the optional build of 1.2 and 1.3 does not exist on this line.
- 1.4 (2026-12-06): raise the headline statement range to 10-40, spanning the non-relativistic, relativistic Dirac-Maxwell, multivector, and certification spine (maintainer, 2026-12-06).
- 1.3 (2026-12-05): rule 5 excepts the headlines of the optional build, which its own script reproduces (maintainer,
  2026-12-05, accepting the question that quoted these words).
- 1.2 (2026-12-05): a headline statement may live in the optional build, in the words added under Approval
  (maintainer, 2026-12-05; the confirmation reached the agent that entered them as a relayed message).
- 1.1 (2026-12-04): approval is required for headline statements and their definitions, not for every theorem
  (maintainer: "ok mark the headline statements and amend the standard").
- 1.0 (2026-12-04): first adoption.

## Review of headline statements

Beyond checking that the words claim no more than the statement, the independent review of each headline looks for the
weakest assumptions under which it still holds: for each hypothesis, either a weaker one that suffices (proved), a
counterexample when it is dropped (proved or shown), or "not settled". The result is reported beside the headline and
changes nothing without the maintainer's approval (requested 2026-12-04).
