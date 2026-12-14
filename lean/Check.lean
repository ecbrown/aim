/- Copyright (C) 2026 Eric Brown -/
/-
One command for the proof standard (`STANDARD.md`). In `lean/`:

    lake env lean --run Check.lean            # check, and regenerate ledger, statements, headlines, axioms
    lake env lean --run Check.lean --verify   # the same, but fail if the generated files are out of date

It fails on: a build error; a forbidden word anywhere in a source, scanned before the build (list below); an added option in
`lakefile.toml`; a Mathlib checkout that is not the pinned, unmodified revision; a module that the root file does
not import; any message of kind `hasSorry` or any error when each source is elaborated again on its own; a module
that `leanchecker` (kernel replay) rejects; an axiom beyond `propext`, `Classical.choice`, `Quot.sound`; a
declaration without an annotation; a change of `approvals.json` during the run. It reports lapsed approvals and
never writes `approvals.json`. It trusts the Lean toolchain, the downloaded Mathlib build, this file and
`report/Report.lean`; whoever can edit those can defeat it.
-/

def command (cmd : String) (args : Array String) : IO Unit := do
  let child ← IO.Process.spawn { cmd, args }
  let code ← child.wait
  unless code == 0 do throw (IO.userError s!"{cmd} {args} failed with code {code}")

def capture (cmd : String) (args : Array String) : IO String := do
  let out ← IO.Process.output { cmd, args }
  unless out.exitCode == 0 do
    throw (IO.userError s!"{cmd} {args} failed with code {out.exitCode}\n{out.stdout}\n{out.stderr}")
  return out.stdout

def has (text part : String) : Bool := (text.splitOn part).length > 1

/-- Words that may not occur anywhere in a source of the library: ways to assume, to skip the kernel, to hide a
warning, to run code while building, or to change how statements are printed. -/
def forbiddenWords : List String :=
  ["sorry", "admit", "axiom", "native_decide", "sorryAx", "ofReduceBool", "skipKernelTC", "debug", "set_option",
   "run_tac", "run_cmd", "run_elab", "run_meta", "eval", "exit", "elab", "elab_rules", "macro", "macro_rules", "syntax",
   "initialize", "builtin_initialize", "unsafe", "implemented_by", "extern", "opaque", "proof_wanted", "guard_msgs",
   "by_elab", "stop", "csimp", "export", "command_elab", "term_elab", "builtin_command_elab", "builtin_term_elab", "simproc",
   "dsimproc",
   -- ways to make a printed statement look unlike the term that was proved
   "notation", "notation3", "infix", "infixl", "infixr", "prefix", "postfix", "delab", "app_delab", "app_unexpander",
   "declare_syntax_cat", "binder_predicate"]

/-- The words of a text. Every character that is not an ASCII letter, a digit, `_` or `'` separates, so that no
character of another alphabet or bracket joins a word to its neighbour. -/
def words (s : String) : List String :=
  (s.map fun c => if c.isAlphanum || c == '_' || c == '\'' then c else ' ').splitOn " " |>.filter (· != "")

/-- The forms of import line accepted: `import` or `public import`, one space between, one module of Mathlib or of ours,
and nothing else. -/
def isPlainImport (line : String) : Bool :=
  let ok (m : String) : Bool := (m.startsWith "Mathlib." || m.startsWith "AimProofs.") &&
      !(m.splitOn ".").contains "" && m.all fun c => c.isAlphanum || c == '_' || c == '.'
  match line.splitOn " " with
  | ["import", m] => ok m
  | ["public", "import", m] => ok m
  | _ => false

def main (argv : List String) : IO Unit := do
  let verify := argv.contains "--verify"
  let approvals ← IO.FS.readFile "approvals.json"
  -- read before anything is built: elaborating a source runs code, which could rewrite files
  let body ← IO.FS.readFile "report/Report.lean"
  let entries ← System.FilePath.readDir "AimProofs"
  for p in ← System.FilePath.walkDir "AimProofs" do
    if p.extension == some "lean" && p.parent != some "AimProofs" then
      throw (IO.userError s!"{p}: sources in subdirectories are not covered by this check")
  let names := (entries.filterMap fun e =>
      if e.path.extension == some "lean" then e.path.fileStem else none).qsort (· < ·)
  let modules := names.map ("AimProofs." ++ ·)
  -- the project file: one requirement, no compiler or elaborator options
  let lakefile ← IO.FS.readFile "lakefile.toml"
  for bad in ["debug", "leanOptions", "LeanArgs", "moreServerOptions", "srcDir", "-D"] do
    if has lakefile bad then throw (IO.userError s!"lakefile.toml contains `{bad}`")
  unless (lakefile.splitOn "[[require]]").length == 2 && (lakefile.splitOn "[[lean_lib]]").length == 2 do
    throw (IO.userError "lakefile.toml: exactly one requirement and one library expected")
  if ← System.FilePath.pathExists "lakefile.lean" then throw (IO.userError "lakefile.lean is not allowed")
  let rootText ← IO.FS.readFile "AimProofs.lean"
  for m in modules do
    unless (rootText.splitOn "\n").contains s!"import {m}" do
      throw (IO.userError s!"AimProofs.lean does not import {m}")
  -- the sources are scanned before anything of theirs is elaborated: raw text, comments and literals included,
  -- so there is nothing to parse and nothing to confuse
  let optSources (dir : System.FilePath) : IO (Array String) := do
    return ((← System.FilePath.walkDir dir).filterMap fun p =>
      if p.extension == some "lean" then some p.toString else none).qsort (· < ·)
  let scanned := #["AimProofs.lean"] ++ names.map (fun n => s!"AimProofs/{n}.lean") ++
    (← optSources "optional-densities")
  let mut found : Array String := #[]
  for file in scanned do
    let text ← IO.FS.readFile file
    for w in words text do
      -- a number or character literal ends without a space: `0notation`, `'a'initialize`, `'\n'initialize`
      if forbiddenWords.any (fun f => w == f || ((w.front.isDigit || w.front == '\'') && w.endsWith f) || w.endsWith ("'" ++ f)) then
        found := found.push s!"{file}: forbidden word {w}"
    -- a command that begins with `#` needs no space after it: `#evalIO.println`, `#exitx`, `#guard_msgsin`
    for piece in (text.splitOn "#").drop 1 do
      for f in forbiddenWords do
        if piece.startsWith f then found := found.push s!"{file}: forbidden word #{f}"
  unless found.isEmpty do throw (IO.userError ("\n".intercalate found.toList))
  -- only Mathlib and our own modules may be imported, in the plain forms
  for file in scanned do
    for line in (← IO.FS.readFile file).splitOn "\n" do
      if (words line).contains "import" && !isPlainImport line then
        throw (IO.userError s!"{file}: not a plain import line: {line}")
  -- Mathlib must come prebuilt; a failed download is tolerated only if compiled files are already there
  try command "lake" #["exe", "cache", "get"]
  catch e =>
    unless ← System.FilePath.pathExists ".lake/packages/mathlib/.lake/build/lib/lean/Mathlib.olean" do throw e
    IO.println "cache download failed; using the compiled Mathlib already present"
  let manifest ← IO.FS.readFile "lake-manifest.json"
  let rev := (← capture "git" #["-C", ".lake/packages/mathlib", "rev-parse", "HEAD"]).trimAscii.toString
  unless has manifest rev do throw (IO.userError s!"Mathlib checkout {rev} is not the revision in lake-manifest.json")
  let dirty ← capture "git" #["-C", ".lake/packages/mathlib", "status", "--porcelain", "--untracked-files=no"]
  unless dirty.trimAscii.toString == "" do throw (IO.userError s!"the Mathlib checkout is modified:\n{dirty}")
  -- the axiom listing is regenerated below; emptied first, so that a renamed theorem cannot block its own update
  unless verify do
    IO.FS.writeFile "AimProofs/AxiomsCheck.lean"
      (String.join (modules.toList.filterMap fun m => if m == "AimProofs.AxiomsCheck" then none else some s!"import {m}\n"))
  command "lake" (#["build", "AimProofs"] ++ modules)
  -- elaborate every source again and read the messages, `example`s included
  for file in #["AimProofs.lean"] ++ names.map (fun n => s!"AimProofs/{n}.lean") do
    let out ← capture "lake" #["env", "lean", "--json", file]
    for line in out.splitOn "\n" do
      if has line "\"kind\":\"hasSorry\"" || has line "\"severity\":\"error\"" then
        throw (IO.userError s!"{file}: {line}")
  IO.println s!"elaborated {names.size} modules: no sorry, no errors"
  -- kernel replay, one module at a time
  for m in modules do
    command "lake" #["env", "leanchecker", m]
  IO.println s!"leanchecker accepted {modules.size} modules"
  let imports := "import Mathlib\n" ++ String.join (modules.toList.map fun m => s!"import {m}\n")
  let list := ", ".intercalate (modules.toList.map ("`" ++ ·))
  let main := s!"\nset_option maxHeartbeats 0 in\nset_option maxRecDepth 100000 in\n#eval show Lean.Meta.MetaM Unit from AimReport.run [{list}] {verify}\n"
  IO.FS.createDirAll ".lake/aim-report"
  IO.FS.writeFile ".lake/aim-report/Run.lean" (imports ++ body ++ main)
  command "lean" #[".lake/aim-report/Run.lean"]
  -- the axiom listing for every theorem
  command "lake" #["build", "AimProofs.AxiomsCheck"]
  let axioms ← capture "lake" #["env", "lean", "AimProofs/AxiomsCheck.lean"]
  if verify then
    unless (← IO.FS.readFile "axioms.txt") == axioms do throw (IO.userError "axioms.txt is not up to date")
  else IO.FS.writeFile "axioms.txt" axioms
  unless (← IO.FS.readFile "approvals.json") == approvals do
    throw (IO.userError "approvals.json changed during the run")
  IO.println "check passed"
