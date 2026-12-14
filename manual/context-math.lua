-- Copyright (C) 2026 Eric Brown
-- Pandoc passes DocBook math through as TeX. Translate the manual's
-- two-column display alignments to the native ConTeXt math environment.
function Math(math)
  math.text = math.text:gsub("\\operatorname{([^{}]+)}", "\\mathop{\\mathrm{%1}}\\nolimits ")
  math.text = math.text:gsub("\\mathsf%f[^%a]", "\\mathss")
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
