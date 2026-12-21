-- Copyright (C) 2026 Eric C. Brown
-- Preserve mathematical sidebars as blocks in each typeset edition.
function Div(div)
  if not div.classes:includes('sidebar') then
    return nil
  end
  local opening, closing
  if FORMAT == 'latex' then
    opening, closing = '\\begin{aimmathhelp}', '\\end{aimmathhelp}'
  elseif FORMAT == 'context' then
    opening, closing = '\\startAIMMathHelp', '\\stopAIMMathHelp'
  else
    return nil
  end
  local blocks = pandoc.List({pandoc.RawBlock(FORMAT, opening)})
  for _, block in ipairs(div.content) do
    if block.t == 'Div' and block.classes:includes('title') then
      for _, title in ipairs(block.content) do
        if title.t == 'Plain' or title.t == 'Para' then
          blocks:insert(pandoc.Para({pandoc.Strong(title.content)}))
        else
          blocks:insert(title)
        end
      end
    else
      blocks:insert(block)
    end
  end
  blocks:insert(pandoc.RawBlock(FORMAT, closing))
  return blocks
end
