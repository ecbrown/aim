/- Copyright (C) 2026 Eric Brown -/
/-
PROPOSAL, not wired into the site build. In `lean/`:  lake env lean --run CiteCheck.lean

The citation rule of `STANDARD.md`: a page may present as proved only an approved headline statement. Pages would
mark such a sentence with `data-lean-proved="AimProofs.name"`. This script fails on a mark that names anything
not recorded as citable in `ledger.json`, and lists unmarked pages that mention Lean, for a human to read: no
program can tell from prose whether a sentence claims a proof. A real site check would live in `tools/` and be
called by `tools/build_site.py`.
-/
import Lean.Data.Json

open Lean

def main : IO Unit := do
  let ledger ← IO.ofExcept (Json.parse (← IO.FS.readFile "ledger.json"))
  let decls := (ledger.getObjValD "declarations").getArr?.toOption.getD #[]
  let citable := decls.filterMap fun d =>
    if (d.getObjValD "citable").getBool?.toOption == some true then (d.getObjValD "name").getStr?.toOption else none
  let mut bad := 0
  for e in ← System.FilePath.readDir "../site/articles" do
    unless e.path.extension == some "html" do continue
    let text ← IO.FS.readFile e.path
    let marks := (text.splitOn "data-lean-proved=\"").drop 1 |>.map fun s => (s.splitOn "\"").head!
    for n in marks do
      unless citable.contains n do
        IO.println s!"FAIL {e.fileName}: cites {n}, which is not an approved headline"
        bad := bad + 1
    if marks.isEmpty && (text.splitOn "Lean").length > 1 then IO.println s!"read by hand: {e.fileName} mentions Lean"
  IO.println s!"{citable.size} citable statements; {bad} bad citation(s)"
  unless bad == 0 do throw (IO.userError "citation rule violated")
