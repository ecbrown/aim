-- Copyright (C) 2026 Eric C. Brown
-- Preserve the literal token while allowing long ABI names, paths and SHA-256
-- digests to wrap at the edge of a printed line.
function Code(code)
  if #code.text == 64 and code.text:match("^%x+$") then
    local chunks = {}
    for chunk in code.text:gmatch("........") do
      table.insert(chunks, chunk)
    end
    return pandoc.RawInline("latex", "\\texttt{" .. table.concat(chunks, "\\allowbreak{}") .. "}")
  end
  local document = pandoc.Pandoc({pandoc.Plain({code})})
  local tex = pandoc.write(document, "latex"):gsub("\\_", "\\_\\allowbreak{}")
                :gsub("/", "/\\allowbreak{}"):gsub("%-", "-\\allowbreak{}")
  return pandoc.RawInline("latex", tex)
end
