/- Copyright (C) 2026 Eric Brown -/
/-
Body of the report generator. `Check.lean` puts the imports of Mathlib and of every module found on disk in front
of this text and runs it; it is not a module of the library.
-/
open Lean Meta Elab Command

namespace AimReport

def root : Name := `AimProofs
def allowedAxioms : List Name := [``propext, ``Classical.choice, ``Quot.sound]
def isOursModule (env : Environment) (n : Name) : Option Name := do
  let idx ← env.getModuleIdxFor? n
  let m := env.header.moduleNames[idx.toNat]!
  if m.getRoot == root then some m else none

def packageOf (m : Name) : String :=
  match m.getRoot.toString with
  | "AimProofs" => "ours"
  | "Init" | "Std" | "Lean" => "Lean core"
  | "Mathlib" => "Mathlib"
  | r => r

/-- Declarations written in a source file; generated companions are folded into their parent. -/
def isListed (n : Name) : MetaM Bool := do
  let env ← getEnv
  if (isOursModule env n).isNone then return false
  if n.isInternalDetail || isAuxRecursor env n || isNoConfusion env n || env.isProjectionFn n then return false
  match env.find? n with
  | some (.ctorInfo _) | some (.recInfo _) | some (.quotInfo _) | none => return false
  | _ => return (← findDeclarationRanges? n).isSome

def valueOf : ConstantInfo → Option Expr
  | .thmInfo v => some v.value
  | .defnInfo v => some v.value
  | .opaqueInfo v => some v.value
  | _ => none

/-- Constants used directly by one constant, constructors of structures included. -/
def directConstants (env : Environment) (n : Name) : Array Name := Id.run do
  let some ci := env.find? n | return #[]
  let mut out := ci.type.getUsedConstants
  if let some v := valueOf ci then out := out ++ v.getUsedConstants
  if let .inductInfo v := ci then
    for c in v.ctors do
      out := out.push c
      if let some cc := env.find? c then out := out ++ cc.type.getUsedConstants
  return out

/-- External constants used by `n`, looking through our unlisted auxiliary declarations; also our listed ones. -/
partial def dependencies (n : Name) : MetaM (Array Name × Array Name) := do
  let env ← getEnv
  let mut seen : NameSet := NameSet.empty.insert n
  let mut ext : NameSet := {}
  let mut own : NameSet := {}
  let mut todo := directConstants env n
  while !todo.isEmpty do
    let c := todo.back!
    todo := todo.pop
    if seen.contains c then continue
    seen := seen.insert c
    if (isOursModule env c).isNone then ext := ext.insert c
    else if ← isListed c then own := own.insert c
    else
      -- an auxiliary or generated constant: attribute it to a listed parent if it is a field or constructor
      let p := c.getPrefix
      if p != n && (← isListed p) && (env.isProjectionFn c || (env.find? c matches some (.ctorInfo _))) then
        own := own.insert p
      else todo := todo ++ directConstants env c
  let sortN (s : NameSet) := (s.toList.toArray).qsort fun a b => a.toString < b.toString
  return (sortN ext, sortN own)

/-! A canonical text of expressions, with every proof replaced by a marker. -/

partial def eraseProofs (e : Expr) : MetaM Expr :=
  Meta.transform e (pre := fun s => do
    if s.hasLooseBVars then return .continue
    if ← isProof s then
      -- what is proved is fixed by the position of the proof, so the proof leaves only a marker
      return .done (mkConst `_proof)
    return .continue)

structure Enc where
  ids : Std.HashMap Expr Nat := {}
  lines : Array String := #[]

partial def encode (e : Expr) : StateM Enc Nat := do
  if let some i := (← get).ids[e]? then return i
  let line ← match e with
    | .bvar i => pure s!"b {i}"
    | .sort l => pure s!"s {l}"
    | .const n ls => pure s!"c {n} {ls}"
    | .app f a => do pure s!"a {← encode f} {← encode a}"
    | .lam _ t b bi => do pure s!"l {repr bi} {← encode t} {← encode b}"
    | .forallE _ t b bi => do pure s!"p {repr bi} {← encode t} {← encode b}"
    | .letE _ t v b _ => do pure s!"t {← encode t} {← encode v} {← encode b}"
    | .lit (.natVal k) => pure s!"n {k}"
    | .lit (.strVal s) => pure s!"q {s.quote}"
    | .mdata _ b => do pure s!"m {← encode b}"
    | .proj s i b => do pure s!"j {s} {i} {← encode b}"
    | .fvar _ | .mvar _ => pure "free"
  let i := (← get).lines.size
  modify fun s => { ids := s.ids.insert e i, lines := s.lines.push line }
  return i

def canonical (e : Expr) : String :=
  let (_, s) := (encode e).run {}
  "\n".intercalate s.lines.toList

/-- Our definitions on which a statement rests: those in its type, and recursively those in their types and values.
Theorems are proofs, not definitions, and are left out; constructors and fields count as their structure. -/
partial def definitionsUsed (n : Name) : MetaM (Array Name) := do
  let env ← getEnv
  let some ci := env.find? n | return #[]
  let mut seen : NameSet := {}
  let mut out : NameSet := {}
  let mut todo := ci.type.getUsedConstants
  while !todo.isEmpty do
    let c := todo.back!
    todo := todo.pop
    if seen.contains c || (isOursModule env c).isNone then continue
    let some cc := env.find? c | continue
    seen := seen.insert c
    if cc matches .thmInfo _ then continue
    if let .ctorInfo v := cc then todo := todo.push v.induct
    else if env.isProjectionFn c then todo := todo.push c.getPrefix
    else
      out := out.insert c
      todo := todo ++ directConstants env c
  return (out.toList.toArray).qsort fun a b => a.toString < b.toString

def statementText (n : Name) : MetaM String := do
  let env ← getEnv
  let some ci := env.find? n | throwError "missing {n}"
  let mut out := s!"statement {n} {ci.levelParams}\n" ++ canonical (← eraseProofs ci.type)
  for d in ← definitionsUsed n do
    let some dc := env.find? d | continue
    out := out ++ s!"\ndefinition {d}\n" ++ canonical (← eraseProofs dc.type)
    match dc with
    | .defnInfo v => out := out ++ "\nvalue\n" ++ canonical (← eraseProofs v.value)
    | .inductInfo v =>
      for c in v.ctors do
        if let some cc := env.find? c then out := out ++ s!"\nconstructor {c}\n" ++ canonical (← eraseProofs cc.type)
      -- the fields in order: a projection is named in a statement, and which argument it takes is fixed only here
      if isStructure env d then out := out ++ s!"\nfields {(getStructureFields env d).toList}"
    | _ => pure ()
  return out

def sha256 (text : String) : IO String := do
  let tmp : System.FilePath := ".lake/aim-report/hash.txt"
  IO.FS.writeFile tmp text
  let out ← IO.Process.output { cmd := "sha256sum", args := #[tmp.toString] }
  unless out.exitCode == 0 do throw (IO.userError "sha256sum failed")
  return (out.stdout.takeWhile (· != ' ')).toString

/-! Source scan. -/

/-- Lean source with comments and string literals blanked. -/
partial def stripComments (s : String) : String := Id.run do
  let cs := s.toList.toArray
  let mut out := ""
  let mut i := 0
  let mut depth := 0
  let mut line := false
  let mut str := false
  while i < cs.size do
    let c := cs[i]!
    let d := cs.getD (i+1) ' '
    if line then
      if c == '\n' then line := false; out := out.push c
      i := i + 1
    else if str then
      if c == '\\' then i := i + 2
      else
        if c == '"' then str := false
        i := i + 1
    else if c == '/' && d == '-' then depth := depth + 1; i := i + 2
    else if depth > 0 then
      if c == '-' && d == '/' then depth := depth - 1; i := i + 2
      else
        if c == '\n' then out := out.push c
        i := i + 1
    else if c == '-' && d == '-' then line := true; i := i + 2
    else if c == '\'' && (i == 0 || !(cs[i-1]!.isAlphanum || cs[i-1]! == '_' || cs[i-1]! == '\'')) &&
        (d == '\\' || cs.getD (i+2) ' ' == '\'') then
      i := i + (if d == '\\' then 4 else 3)
    else if c == '"' then str := true; i := i + 1
    else out := out.push c; i := i + 1
  return out

def words (s : String) : List String :=
  (s.map fun c => if c.isAlphanum || c == '_' || c == '\'' || c.val > 127 then c else ' ').splitOn " " |>.filter (· != "")

/-- Names introduced by declaration keywords in a source text, and the number of unnamed examples. -/
def sourceDeclarations (code : String) : List String × Nat := Id.run do
  let mut names : List String := []
  let mut examples := 0
  for l in code.splitOn "\n" do
    let ts := (l.splitOn " ").filter (· != "")
    if l.startsWith " " then continue
    let ts := ts.dropWhile fun t => t == "noncomputable" || t == "private" || t == "protected" || t.startsWith "@["
    match ts with
    | "example" :: _ => examples := examples + 1
    | k :: n :: _ =>
      if ["theorem", "lemma", "def", "structure", "abbrev"].contains k then
        names := ((n.splitOn "(").head!.splitOn ":").head! :: names
    | _ => pure ()
  return (names.reverse, examples)

/-! Annotations written by hand. -/

abbrev Fields := Std.HashMap String String

/-- Blocks headed `## name`, `@module name` or `@planned name`, followed by `key: value` lines. -/
def parseAnnotations (s : String) : Std.HashMap String Fields := Id.run do
  let mut out : Std.HashMap String Fields := {}
  let mut cur : String := ""
  for l in s.splitOn "\n" do
    if l.startsWith "## " then cur := (l.drop 3).trimAscii.toString; out := out.insert cur {}
    else if l.startsWith "@module " || l.startsWith "@planned " then cur := l.trimAscii.toString; out := out.insert cur {}
    else if cur != "" && !l.startsWith "#" then
      match l.splitOn ": " with
      | k :: v :: rest => out := out.insert cur ((out.getD cur {}).insert k (": ".intercalate (v :: rest)))
      | _ => pure ()
  return out

def requiredFields : List String := ["plain", "assumes", "not", "upstream", "claim", "page", "origin", "register"]

/-- The identifiers of the entries in the tables of `POSTULATES.md`. -/
def registerIds (text : String) : List String :=
  (text.splitOn "\n").filterMap fun l =>
    match l.splitOn "|" with
    | _ :: c :: _ :: _ =>
      let c := c.trimAscii.toString
      match c.toList with
      | h :: t => if "ABCDEFGHS".toList.contains h && !t.isEmpty && t.all Char.isDigit then some c else none
      | _ => none
    | _ => none

def minHeadlines : Nat := 10
-- STANDARD.md 1.5: 10 to 80 headline statements
def maxHeadlines : Nat := 80

structure Entry where
  name : Name
  module : Name
  kind : String
  status : String
  sig : String
  doc : String
  axioms : Array Name
  external : Array (Name × Name × String × String)
  own : Array Name
  uses : Array Name
  hash : String
  upstreamExact : Array Name
  ann : Fields
  state : String
  headline : Option Nat

def kindOf (env : Environment) : ConstantInfo → String
  | .thmInfo _ => "theorem"
  | .defnInfo _ => "definition"
  | .inductInfo v => if isStructure env v.name then "structure" else "inductive"
  | .axiomInfo _ => "axiom"
  | _ => "other"

def normalizedType (ci : ConstantInfo) : Expr :=
  ci.type.instantiateLevelParams ci.levelParams
    ((List.range ci.levelParams.length).map fun i => .param (Name.mkSimple s!"u{i}"))

def firstLines (p : System.FilePath) : IO String := do
  if ← p.pathExists then
    let ls := ((← IO.FS.readFile p).splitOn "\n").map (·.trimAscii.toString) |>.filter (· != "")
    return " ".intercalate (ls.take 2)
  else return "no LICENSE file found"

def pageLink (site : Json) (slug : String) : String := Id.run do
  if slug == "none" then return "none"
  let pages := (site.getObjValD "pages").getArr?.toOption.getD #[]
  for p in pages do
    if (p.getObjValD "slug").getStr?.toOption == some slug then
      let st := ((p.getObjValD "review").getObjValD "status").getStr?.toOption.getD "unknown"
      return s!"[{slug}](https://ecbrown.github.io/AIM/{slug}/) (page review: {st})"
  return s!"`{slug}` (source `site/articles/{slug}.html`, not listed in site.json)"

def run (modules : List Name) (verifyOnly : Bool) : MetaM Unit := do
  let env ← getEnv
  IO.FS.createDirAll ".lake/aim-report"
  let mut failures : Array String := #[]
  -- sources
  let mut declaredInSource : List (Name × String) := []
  let mut examples : Array (Name × Nat) := #[]
  let mut files : List System.FilePath := ["AimProofs.lean"]
  for m in modules do files := files ++ [modToFilePath "." m "lean"]
  for m in modules do
    let (ns, k) := sourceDeclarations (stripComments (← IO.FS.readFile (modToFilePath "." m "lean")))
    declaredInSource := declaredInSource ++ ns.map (m, ·)
    if k > 0 then examples := examples.push (m, k)
  -- nothing outside the pinned packages may be imported
  for m in env.header.moduleNames do
    unless ["AimProofs", "Init", "Std", "Lean", "Lake", "Mathlib", "Batteries", "Aesop", "Qq", "ProofWidgets",
        "Plausible", "ImportGraph", "LeanSearchClient", "Cli"].contains m.getRoot.toString do
      failures := failures.push s!"import of the unexpected module {m}"
  for m in env.header.moduleNames do
    if m.getRoot == root && m != root && !modules.contains m then
      failures := failures.push s!"module {m} is imported but not among the sources checked"
  -- declarations
  let mut ours : Array Name := #[]
  let candidates := env.constants.fold (init := #[]) fun acc n _ => if (isOursModule env n).isSome then acc.push n else acc
  for n in candidates do
    if ← isListed n then ours := ours.push n
  ours := ours.qsort fun a b => a.toString < b.toString
  for (m, s) in declaredInSource do
    unless ours.any (fun n => isOursModule env n == some m && ("." ++ n.toString).endsWith ("." ++ s)) do
      failures := failures.push s!"declaration `{s}` in {m} is in the source but not in the ledger"
  -- every constant of ours, listed or not, must rest on the allowed axioms only
  for n in candidates do
    for a in ← collectAxioms n do
      unless allowedAxioms.contains a do failures := failures.push s!"{n} depends on the axiom {a}"
    if env.find? n matches some (.axiomInfo _) then failures := failures.push s!"{n} is an added axiom"
  -- identical statements elsewhere in the imported libraries
  let mut byType : Std.HashMap Expr (Array Name) := {}
  for n in ours do
    if let some ci@(.thmInfo _) := env.find? n then
      let t := normalizedType ci
      byType := byType.insert t ((byType.getD t #[]).push n)
  let identical : Std.HashMap Name (Array Name) := env.constants.fold (init := {}) fun acc n ci =>
    if (isOursModule env n).isSome || n.isInternalDetail then acc else
    match ci with
    | .thmInfo _ =>
      match byType[normalizedType ci]? with
      | some mine => mine.foldl (fun a o => a.insert o ((a.getD o #[]).push n)) acc
      | none => acc
    | _ => acc
  let ann := parseAnnotations (← IO.FS.readFile "annotations.txt")
  let approvals ← IO.ofExcept (Json.parse (← IO.FS.readFile "approvals.json"))
  let appr := approvals.getObjValD "approvals"
  let manifest ← IO.ofExcept (Json.parse (← IO.FS.readFile "lake-manifest.json"))
  let toolchain := (← IO.FS.readFile "lean-toolchain").trimAscii.toString
  let packages := (manifest.getObjValD "packages").getArr?.toOption.getD #[]
  let str (j : Json) (k : String) := (j.getObjValD k).getStr?.toOption.getD ""
  let mathlibRev := packages.foldl (fun acc p => if str p "name" == "mathlib" then str p "rev" else acc) ""
  let site ← IO.ofExcept (Json.parse (← IO.FS.readFile "../site.json"))
  let mut entries : Array Entry := #[]
  let knownIds := registerIds (← IO.FS.readFile "POSTULATES.md")
  if knownIds.isEmpty then failures := failures.push "no register entries found in POSTULATES.md"
  let mut currentHashes : Std.HashMap String String := {}
  for n in ours do
    let some ci := env.find? n | continue
    let some m := isOursModule env n | continue
    let kind := kindOf env ci
    let axs := (← collectAxioms n).qsort fun a b => a.toString < b.toString
    let status ← if kind == "theorem" then pure "proved"
      else if ci.type.isProp then pure "stated only" else pure "definition"
    let status := if ci.type == .sort .zero && kind == "definition" then "stated only" else if kind == "theorem" then status else "definition"
    let sig := toString (← PrettyPrinter.ppSignature n).fmt
    let (ext, own) ← dependencies n
    let external := ext.map fun c =>
      let md := match env.getModuleIdxFor? c with
        | some i => env.header.moduleNames[i.toNat]!
        | none => .anonymous
      let k := match env.find? c with
        | some (.thmInfo _) => "theorem"
        | some (.defnInfo _) => "definition"
        | some (.axiomInfo _) => "axiom"
        | _ => "type or constructor"
      (c, md, packageOf md, k)
    let mut fields : Fields := ann.getD s!"@module {m}" {}
    match ann[n.toString]? with
    | some f => for (k, v) in f.toList do fields := fields.insert k v
    | none => failures := failures.push s!"no annotation for {n}"
    if ann.contains n.toString then
      unless (ann.getD n.toString {}).contains "plain" do failures := failures.push s!"no plain words for {n}"
      for k in requiredFields do
        unless fields.contains k do failures := failures.push s!"annotation of {n} lacks `{k}`"
    -- the entries a declaration uses: its own annotation and those of our definitions in its statement
    let entriesOf (name : Name) (m : Name) : List String :=
      let f := (ann.getD name.toString {}).get? "register" |>.getD ((ann.getD s!"@module {m}" {}).getD "register" "")
      (f.splitOn ",").map (·.trimAscii.toString) |>.filter fun r => r != "" && r != "none"
    let uses ← definitionsUsed n
    let mut regs := entriesOf n m
    for d in uses do
      -- `inherit: no`: the entries describe what the definition carries, not what every statement naming it uses
      if (ann.getD d.toString {}).get? "inherit" == some "no" then continue
      if let some dm := isOursModule env d then
        for r in entriesOf d dm do
          unless regs.contains r do regs := regs ++ [r]
    regs := (regs.toArray.qsort (· < ·)).toList
    for r in regs do
      unless knownIds.contains r do failures := failures.push s!"{n}: register entry {r} is not in POSTULATES.md"
    fields := fields.insert "register" (if regs.isEmpty then "none" else ", ".intercalate regs)
    -- a headline (or candidate) hash covers the words the reader approves as well as the statement
    let block := ann.getD n.toString {}
    let words := if block.contains "headline" || block.contains "candidate" then
        "\nplain " ++ fields.getD "plain" "" ++ "\nassumes " ++ fields.getD "assumes" "" ++ "\nnot " ++ fields.getD "not" ""
      else ""
    let hash ← if kind == "theorem" then sha256 ((← statementText n) ++ words) else pure ""
    let mut state := "proposed"
    if kind == "theorem" then
      currentHashes := currentHashes.insert n.toString hash
      let a := appr.getObjValD hash
      if str a "state" != "" then
        state := str a "state"
        unless ["proposed", "reviewed", "approved", "disputed"].contains state do
          failures := failures.push s!"approvals.json: unknown state {state}"
        if str a "theorem" != n.toString then failures := failures.push s!"approvals.json: {hash} names another theorem"
        if state != "proposed" && state != "disputed" && (str a "toolchain" != toolchain || str a "mathlib" != mathlibRev) then
          state := "proposed"
          IO.println s!"LAPSED (pins changed): {n}"
    let headline := (ann.getD n.toString {}).get? "headline" |>.bind String.toNat?
    if (ann.getD n.toString {}).contains "headline" then
      if headline.isNone then failures := failures.push s!"{n}: headline needs a number"
      if kind != "theorem" then failures := failures.push s!"{n}: only a theorem can be a headline"
      for k in ["plain", "assumes", "not"] do
        unless (ann.getD n.toString {}).contains k do failures := failures.push s!"headline {n} needs its own `{k}`"
    if kind == "theorem" && headline.isNone && state == "approved" then
      failures := failures.push s!"approvals.json: {n} is supporting; only headline statements can be approved"
    entries := entries.push
      { name := n, module := m, kind, status, sig, doc := (← findDocString? env n).getD "", axioms := axs, external, own,
        uses, hash, upstreamExact := (identical.getD n #[]), ann := fields, state, headline }
  let heads := (entries.filter (·.headline.isSome)).qsort fun a b => a.headline.getD 0 < b.headline.getD 0
  unless heads.size ≥ minHeadlines && heads.size ≤ maxHeadlines do
    failures := failures.push s!"{heads.size} headline statements; the standard asks for {minHeadlines} to {maxHeadlines}"
  for h in heads, i in [1:heads.size+1] do
    unless h.headline == some i do failures := failures.push s!"headline numbers must run 1, 2, ... without gaps or repeats (at {h.name})"
  -- lapsed approvals and stale annotations
  let mut lapsed : Array String := #[]
  if let .ok o := appr.getObj? then
    for (h, a) in o.toList do
      let t := str a "theorem"
      if currentHashes[t]? != some h then
        lapsed := lapsed.push s!"{t}: the record `{str a "state"}` for hash {h} no longer matches the current statement"
  let mut planned : Array (String × Fields) := #[]
  for (k, f) in ann.toList do
    if k.startsWith "@planned " then
      let n := (k.drop 9).toString
      if ours.any (·.toString == n) then failures := failures.push s!"{n} is marked planned but exists"
      planned := planned.push (n, f)
    else if !k.startsWith "@module " && !ours.any (·.toString == k) then
      failures := failures.push s!"annotation for {k}, which is not a declaration of ours"
  planned := planned.qsort fun a b => a.1 < b.1
  -- licences
  let mut licences : Array (String × String × String) := #[]
  for p in packages do
    let name := str p "name"
    let mut dir : System.FilePath := ".lake/packages" / name
    unless ← dir.pathExists do dir := ".lake/packages" / "Cli"
    licences := licences.push (name, str p "rev", ← firstLines (dir / "LICENSE"))
  licences := licences.qsort fun a b => a.1 < b.1
  licences := licences.push ("Lean core", toolchain, ← firstLines ((← findSysroot) / "LICENSE"))
  -- JSON
  let jn (a : Array Name) : Json := .arr (a.map fun n => .str n.toString)
  let field (e : Entry) (k : String) := e.ann.getD k ""
  let jentries : Array Json := entries.map fun e => Json.mkObj
    [("name", .str e.name.toString), ("module", .str e.module.toString), ("kind", .str e.kind),
     ("status", .str e.status), ("origin", .str (field e "origin")), ("signature", .str e.sig),
     ("axioms", jn e.axioms), ("ownDependencies", jn e.own),
     ("externalDependencies", .arr (e.external.map fun (c, md, pk, k) => Json.mkObj
        [("name", .str c.toString), ("module", .str md.toString), ("package", .str pk), ("kind", .str k)])),
     ("definitionsUsedByStatement", jn e.uses), ("statementHash", .str e.hash), ("approvalState", .str (if e.kind == "theorem" then e.state else "")),
     ("identicalStatementUpstream", jn e.upstreamExact), ("upstreamSearch", .str (field e "upstream")),
     ("claim", .str (field e "claim")), ("page", .str (field e "page")), ("register", .str (field e "register")),
     ("candidateHeadline", .bool (e.ann.contains "candidate")),
     ("headline", match e.headline with | some k => .num k | none => .null),
     ("citable", .bool (e.headline.isSome && e.state == "approved"))]
  let json := (Json.mkObj
    [("toolchain", .str toolchain), ("mathlib", .str mathlibRev),
     ("licences", .arr (licences.map fun (a, b, c) => Json.mkObj [("package", .str a), ("revision", .str b), ("licence", .str c)])),
     ("declarations", .arr jentries),
     ("planned", .arr (planned.map fun (n, f) => Json.mkObj (("name", .str n) :: f.toList.map fun (k, v) => (k, .str v)))),
     ("unnamedExamples", .arr (examples.map fun (m, k) => Json.mkObj [("module", .str m.toString), ("count", .num k)]))]).pretty ++ "\n"
  -- LEDGER.md
  let code (s : String) := "`" ++ s ++ "`"
  let theorems := entries.filter (·.kind == "theorem")
  let mut md := "# Provenance ledger\n\nGenerated by `lake env lean --run Check.lean`; do not edit. Machine-readable: `ledger.json`.\n\n"
  md := md ++ s!"Toolchain `{toolchain}`, Mathlib `{mathlibRev}`.\n\n"
  md := md ++ s!"{entries.size} declarations of ours, of which {theorems.size} theorems. Allowed axioms: `propext`, `Classical.choice`, `Quot.sound`; every declaration of ours was checked against this list.\n\n"
  md := md ++ "Derived by machine: names, kinds, status, axioms, dependencies, identical statements upstream, hashes. Written by hand in `annotations.txt`: origin, claim, page and the upstream search note.\n\n"
  md := md ++ "Upstream search: the generator compares each theorem's elaborated type, up to bound variable names and universe names, with every theorem of the imported Mathlib. That finds only identical statements; reordered, more general or merely equivalent results are not detected by it. The hand-written note says what else was searched.\n\n"
  md := md ++ "## Licences and attribution\n\nOur Lean files are under the repository's MIT licence. Upstream results used as dependencies remain their authors', under their licences; nothing upstream is copied into this directory. A declaration adapted from someone else's source must carry `origin: adapted from ...` and that source's licence header.\n\n| Package | Revision | LICENSE file begins |\n| --- | --- | --- |\n"
  for (a, b, c) in licences do md := md ++ s!"| {a} | `{b}` | {c} |\n"
  md := md ++ "\n## Declarations\n"
  for m in modules do
    let es := entries.filter (·.module == m)
    if es.isEmpty then continue
    md := md ++ s!"\n### {m}\n\n"
    for e in es do
      let thms := e.external.filter fun (_, _, pk, k) => k == "theorem" && pk == "Mathlib"
      let count (p : String) := (e.external.filter fun (_, _, pk, _) => pk == p).size
      md := md ++ s!"#### {code e.name.toString}\n\n"
      md := md ++ s!"- {e.kind}; status: {e.status}; origin: {field e "origin"}\n"
      md := md ++ s!"- axioms: {if e.axioms.isEmpty then "none" else ", ".intercalate (e.axioms.toList.map (code ·.toString))}\n"
      md := md ++ s!"- direct external dependencies: {count "Mathlib"} Mathlib, {count "Lean core"} Lean core, {e.external.size - count "Mathlib" - count "Lean core"} other (all with modules in `ledger.json`)\n"
      unless thms.isEmpty do
        md := md ++ "- Mathlib theorems used directly: " ++ ", ".intercalate (thms.toList.map fun (c, mo, _, _) => s!"`{c}` ({mo})") ++ "\n"
      unless e.own.isEmpty do md := md ++ "- uses of ours: " ++ ", ".intercalate (e.own.toList.map (code ·.toString)) ++ "\n"
      if e.kind == "theorem" then
        md := md ++ s!"- identical statement upstream: {if e.upstreamExact.isEmpty then "none found" else ", ".intercalate (e.upstreamExact.toList.map (code ·.toString))}\n"
      md := md ++ s!"- register entries (POSTULATES.md, own hand-written entries plus those of our definitions in the statement): {field e "register"}\n"
      md := md ++ s!"- upstream search: {field e "upstream"}\n- supports: {field e "claim"} Page: {pageLink site (field e "page")}\n\n"
  md := md ++ "## Planned (no declaration yet)\n\n"
  for (n, f) in planned do md := md ++ s!"- `{n}`: {f.getD "plain" ""}\n"
  md := md ++ "\n## Unnamed examples\n\nChecked by the build and the source scan, but not listed above.\n\n"
  for (m, k) in examples do md := md ++ s!"- {m}: {k}\n"
  -- STATEMENTS.md
  let mut st := "# Statements\n\nGenerated by `lake env lean --run Check.lean` under the rules of `STANDARD.md`; do not edit. Lean checks the proofs; the maintainer reads and approves the statements and the definitions they rest on.\n\n"
  st := st ++ "State comes only from `approvals.json`, keyed by the hash shown. Without a record a statement is proposed. Only approved statements may be cited on the site as proved.\n\n"
  let tally (s : String) := (theorems.filter (·.state == s)).size
  st := st ++ s!"{theorems.size} theorems: {tally "proposed"} proposed, {tally "reviewed"} reviewed, {tally "approved"} approved, {tally "disputed"} disputed.\n\n## Lapsed records\n\n"
  st := st ++ (if lapsed.isEmpty then "None.\n" else "\n".intercalate (lapsed.toList.map ("- " ++ ·)) ++ "\n")
  let tidy (t : String) : String :=
    "\n".intercalate ((t.splitOn "\n").map fun l => " ".intercalate ((l.splitOn " ").map fun w =>
      if (w.splitOn "._proof_").length > 1 then
        "⋯" ++ (if w.endsWith "," then "," else "")
      else w))
  let defText (d : Name) : MetaM String := do
    let some ci := env.find? d | return ""
    let sg := toString (← PrettyPrinter.ppSignature d).fmt
    match ci with
    | .inductInfo v => do
      let some ctor := env.find? v.ctors.head! | return sg
      forallTelescope ctor.type fun xs _ => do
        let mut s := "structure " ++ sg ++ " where"
        for x in xs.toList.drop v.numParams do
          let decl ← x.fvarId!.getDecl
          s := s ++ s!"\n  {decl.userName} : {← ppExpr decl.type}"
        return s
    | .defnInfo v => do
      -- as many parameters as the signature names
      let mut k := 0
      let mut t := ci.type
      while t.isForall && (t.bindingInfo! != .default || !t.bindingName!.hasMacroScopes) do
        k := k + 1
        t := t.bindingBody!
      lambdaBoundedTelescope v.value k fun _ body => do
        return tidy ("def " ++ sg ++ " :=\n  " ++ toString (← ppExpr body))
    | _ => return sg
  let short (x : MetaM String) : MetaM String :=
    withTheReader Core.Context (fun c => { c with openDecls :=
      [.simple `AimProofs [], .simple `AimProofs.Squared [], .simple `AimProofs.Dyadic [],
       .simple `AimProofs.Open [], .simple `AimProofs.Select []] ++ c.openDecls }) x
  let fieldOf (e : Entry) (k : String) := e.ann.getD k ""
  let headBlock (e : Entry) (written : NameSet) : MetaM (String × NameSet) := do
    let mut w := written
    let label := match e.headline with | some k => s!"{k}." | none => "Candidate:"
    let mut s := s!"\n### {label} {code e.name.toString}\n\n- **In words:** {fieldOf e "plain"}\n- **Assumes:** {fieldOf e "assumes"}\n- **Does not show:** {fieldOf e "not"}\n- **Register entries:** {fieldOf e "register"}\n- **Whose:** {fieldOf e "origin"}\n- **Status:** {e.state}{if e.state == "approved" then "" else " (not citable as proved)"}\n- **Hash:** {code e.hash}\n{if e.ann.contains "demote" then "- **Proposed for demotion:** " ++ fieldOf e "demote" ++ "\n" else ""}\n```lean\n{← short (do pure (toString (← PrettyPrinter.ppSignature e.name).fmt))}\n```\n"
    let defs := e.uses.filter fun d => entries.any (·.name == d)
    if defs.isEmpty then s := s ++ "\nRests on no definition of ours.\n"
    else
      s := s ++ "\nDefinitions it rests on: " ++ ", ".intercalate (defs.toList.map (code ·.toString)) ++ ".\n"
      let fresh := defs.filter fun d => !w.contains d
      unless fresh.isEmpty do
        s := s ++ "\nWritten out here at first use:\n\n```lean\n"
        let mut texts : List String := []
        for d in fresh do
          texts := texts ++ [← short (defText d)]
          w := w.insert d
        s := s ++ "\n\n".intercalate texts ++ "\n```\n"
    return (s, w)
  let mut headText := ""
  let mut written : NameSet := {}
  for e in heads do
    let (s, w) ← headBlock e written
    headText := headText ++ s
    written := w
  let cands := entries.filter fun e => e.headline.isNone && e.ann.contains "candidate"
  for c in cands do
    unless c.kind == "theorem" do failures := failures.push s!"{c.name}: only a theorem can be a candidate headline"
  let mut candText := ""
  for e in cands do
    let (s, w) ← headBlock e written
    candText := candText ++ s
    written := w
  let demoted := heads.filter (·.ann.contains "demote")
  let proposal := "\n## Candidates\n\nNot headlines until the maintainer marks them. Proposed exchange, keeping the list at "
    ++ s!"{heads.size - demoted.size + cands.size}: add the {cands.size} below; make supporting "
    ++ ", ".intercalate (demoted.toList.map fun e => s!"{e.headline.getD 0}") ++ ".\n"
  let headTally (s : String) := (heads.filter (·.state == s)).size
  let hl := "# Headline statements\n\nGenerated by `lake env lean --run Check.lean`; do not edit. The rules are in `STANDARD.md`. These are the statements the site would cite, once approved. Lean checks the proofs; the reader approves the words, the statement and the definitions.\n\n"
    ++ s!"{heads.size} headline statements: {headTally "proposed"} proposed, {headTally "reviewed"} reviewed, {headTally "approved"} approved, {headTally "disputed"} disputed. All use only the axioms `propext`, `Classical.choice`, `Quot.sound`. Upstream definitions (Mathlib) are those of revision {code mathlibRev}.\n\nIn the printed Lean the namespace `AimProofs` and its parts are opened; `⋯` stands for a proof that Lean checks; `ContDiff ℝ (↑⊤) f` says that f is infinitely differentiable. Definitions are printed from the compiled files; the source files are the authority.\n"
    ++ headText ++ proposal ++ candText
  st := st ++ "\n## Headline statements\n" ++ headText ++ "\n## Supporting statements\n\nNever cited on the site on their own; they need no approval.\n"
  for m in modules do
    let es := entries.filter (fun e => e.module == m && e.headline.isNone)
    if es.isEmpty then continue
    st := st ++ s!"\n### {m}\n"
    let defs := es.filter (·.kind != "theorem")
    unless defs.isEmpty do
      st := st ++ "\n#### Definitions (chosen)\n\n"
      for e in defs do
        st := st ++ s!"**{code e.name.toString}**. {field e "plain"}\n\n```lean\n{← short (defText e.name)}\n```\n\n"
    for e in es.filter (·.kind == "theorem") do
      st := st ++ s!"\n#### {code e.name.toString}\n\n- **In words:** {field e "plain"}\n- **Assumes:** {field e "assumes"}\n- **Does not show:** {field e "not"}\n- **Whose:** {field e "origin"}\n- **State:** {e.state} (supporting)\n- **Hash:** `{e.hash}`\n"
      unless e.uses.isEmpty do st := st ++ "- **Rests on our definitions:** " ++ ", ".intercalate (e.uses.toList.map (code ·.toString)) ++ "\n"
      st := st ++ s!"\n```lean\n{e.sig}\n```\n"
  for l in lapsed do IO.println s!"LAPSED: {l}"
  IO.println s!"{entries.size} declarations, {theorems.size} theorems; states: {tally "proposed"} proposed, {tally "reviewed"} reviewed, {tally "approved"} approved, {tally "disputed"} disputed; {lapsed.size} lapsed record(s)"
  unless failures.isEmpty do
    for f in failures do IO.println s!"FAIL: {f}"
    throwError "{failures.size} failure(s); nothing written"
  let axiomsSource := "/-\nGenerated by `Check.lean`: one `#print axioms` line for every theorem. The recorded output is `axioms.txt`.\n-/\n"
    ++ String.join (modules.filterMap fun m => if m == `AimProofs.AxiomsCheck then none else some s!"import {m}\n")
    ++ "\n" ++ String.join (theorems.toList.map fun e => s!"#print axioms {e.name}\n")
  for (path, text) in [("ledger.json", json), ("LEDGER.md", md), ("STATEMENTS.md", st), ("HEADLINES.md", hl),
      ("AimProofs/AxiomsCheck.lean", axiomsSource)] do
    if verifyOnly then
      let old ← if ← System.FilePath.pathExists path then IO.FS.readFile path else pure ""
      unless old == text do throwError "{path} is not up to date; run `lake env lean --run Check.lean`"
    else IO.FS.writeFile path text
  IO.println s!"headline statements: {heads.size}; approved: {headTally "approved"}"
  IO.println (if verifyOnly then "verified: generated files are up to date" else "written: ledger.json, LEDGER.md, STATEMENTS.md, HEADLINES.md, AxiomsCheck.lean")

end AimReport
