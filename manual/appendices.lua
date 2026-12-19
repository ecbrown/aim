-- Copyright (C) 2026 Eric C. Brown
-- DocBook retains the appendix hierarchy, but Pandoc's headings omit its numbering.
local appendix_ids = {
  ["app-aim-benchmarks"] = true,
  ["appendix-aim-tests"] = true,
  ["app-qc-hosts"] = true,
  ["app-cli-parameters"] = true
}

function Pandoc(doc)
  local blocks = pandoc.List()
  local appendix = 0
  local counters = {}
  for _, block in ipairs(doc.blocks) do
    if block.t == "Header" then
      if appendix_ids[block.identifier] then
        if appendix == 0 and FORMAT == "latex" then
          blocks:insert(pandoc.RawBlock("latex", "\\appendix"))
        elseif appendix == 0 and FORMAT == "context" then
          blocks:insert(pandoc.RawBlock("context", "\\startappendices"))
        end
        appendix = appendix + 1
        counters = {}
      end
      if appendix > 0 and FORMAT:match("^html") then
        local letter = string.char(64 + appendix)
        local prefix = "Appendix " .. letter
        if block.level > 1 then
          local depth = block.level - 1
          counters[depth] = (counters[depth] or 0) + 1
          for i = depth + 1, #counters do counters[i] = nil end
          prefix = letter .. "." .. table.concat(counters, ".")
        end
        block.classes:insert("unnumbered")
        block.content:insert(1, pandoc.Space())
        block.content:insert(1, pandoc.Span({pandoc.Str(prefix)},
                                            pandoc.Attr("", {"header-section-number"})))
      end
    end
    blocks:insert(block)
  end
  if appendix > 0 and FORMAT == "context" then
    blocks:insert(pandoc.RawBlock("context", "\\stopappendices"))
  end
  doc.blocks = blocks
  return doc
end
