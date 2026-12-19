-- Copyright (C) 2026 Eric C. Brown
-- Pandoc's ConTeXt writer puts every table in a float, \startplacetable ... \stopplacetable, and a float is one box that
-- ConTeXt places whole. A box that is taller than a page is cut off at the bottom of the page (the rows of the table of
-- physical constants that do not fit on it are not in the PDF), and TeX cannot make a box taller than 16383 pt (5.7 m):
-- a table that tall ends the run at \stopplacetable with "Dimension too large" (the inventory of the registered CTest
-- cases, with its 400 rows of two or three lines). A table whose height is estimated at more than LONG_LINES lines of text
-- is therefore placed as a split float, \startplacetable[location={split,none}]: ConTeXt breaks it between rows at the end
-- of a page and, with \setupxtable[header=repeat] of context-setup.tex, repeats the header row on each page, as the longtable
-- of the LaTeX edition does. The shorter tables stay as pandoc writes them, a float that moves to the next page whole. A
-- table with a caption keeps it: each part carries the caption, numbered a, b, c as ConTeXt numbers the parts of a split float.
local LONG_LINES = 30 -- of about 50 that a page holds
local CHARS_PER_LINE = 84 -- of the body font across the whole text width

-- the lines that the text of a cell takes in the share of the text width that its column has
local function cell_lines(cell, share)
    local text = pandoc.utils.stringify(cell.contents)
    local width = math.max(6, math.floor(CHARS_PER_LINE * share))
    return math.max(1, math.ceil((utf8.len(text) or #text) / width))
end

-- the height of the table in lines of text: a row is as high as its highest cell; a column that gives no width has an equal share
local function table_lines(tbl)
    if not tbl.bodies then return 0 end -- a pandoc before 2.10 has another table, and keeps the tables as they were
    local n_col, shares, lines = math.max(1, #tbl.colspecs), {}, 0
    for i, spec in ipairs(tbl.colspecs) do shares[i] = spec[2] or (1 / n_col) end
    local function add(rows)
        for _, row in ipairs(rows) do
            local high = 1
            for i, cell in ipairs(row.cells) do high = math.max(high, cell_lines(cell, shares[i] or (1 / n_col))) end
            lines = lines + high
        end
    end
    add(tbl.head.rows)
    for _, body in ipairs(tbl.bodies) do
        add(body.head)
        add(body.body)
    end
    add(tbl.foot.rows)
    return lines
end

function Table(tbl)
    if table_lines(tbl) <= LONG_LINES then return nil end
    local text = pandoc.write(pandoc.Pandoc({tbl}), "context")
    -- a table without a caption is written with location=none; one with a caption has no location, which is where the text is
    local split, n = text:gsub("^\\startplacetable%[location=none%]", "\\startplacetable[location={split,none}]", 1)
    if n == 0 then split, n = text:gsub("^\\startplacetable%[", "\\startplacetable[location=split,", 1) end
    if n == 0 then
        io.stderr:write("context-tables.lua: a long table is not written as a float of the form that this filter splits\n")
        return nil
    end
    return pandoc.RawBlock("context", split)
end
