-- Copyright (C) 2026 Eric C. Brown
-- Pandoc passes DocBook math through as TeX. Translate the manual's
-- two-column display alignments to the native ConTeXt math environment.
function Code(code)
  if #code.text < 20 or not code.text:match('^[-%w_./()"+]+$') then return nil end
  local digest = #code.text == 64 and code.text:match("^%x+$")
  local chunks, start = {}, 1
  for i = 1, #code.text do
    local c = code.text:sub(i, i)
    if i == #code.text or c == "_" or c == "/" or c == "-" or (digest and i % 8 == 0) then
      table.insert(chunks, "\\type{" .. code.text:sub(start, i) .. "}")
      start = i + 1
    end
  end
  return pandoc.RawInline("context", table.concat(chunks, "\\penalty0\\relax"))
end

function Math(math)
  math.text = math.text:gsub("\\operatorname{([^{}]+)}", "\\mathop{\\mathrm{%1}}\\nolimits ")
  math.text = math.text:gsub("\\mathsf%f[^%a]", "\\mathss")
  math.text = math.text:gsub("\\begin{pmatrix}(.-)\\end{pmatrix}", function(body)
    local rows = {"\\startmatrix[left=\\left(,right=\\right)]"}
    for row in (body .. "\\\\"):gmatch("(.-)\\\\") do
      local columns = {}
      for column in (row .. "&"):gmatch("(.-)&") do
        table.insert(columns, "\\NC " .. column:match("^%s*(.-)%s*$"))
      end
      table.insert(rows, table.concat(columns, " ") .. " \\NC\\NR")
    end
    table.insert(rows, "\\stopmatrix")
    return table.concat(rows, "\n")
  end)
  local body = math.text:match("^%s*\\begin{aligned}%s*(.-)%s*\\end{aligned}%s*$")
  if not body then
    return math
  end

  local rows = {"\\startmathalignment"}
  for row in (body .. "\\\\"):gmatch("(.-)\\\\") do
    local lhs, rhs = row:match("^%s*([^&]-)%s*&%s*([^&]-)%s*$")
    if not lhs then
      error("Expected one math alignment tab in ConTeXt row: " .. row)
    end
    table.insert(rows, "\\NC " .. lhs .. " \\NC " .. rhs .. " \\NR")
  end
  table.insert(rows, "\\stopmathalignment")
  math.text = table.concat(rows, "\n")
  return math
end
