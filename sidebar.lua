-- Fade the chapters which have not been written in the sidebar. A chapter is
-- unwritten while it contains the line "To be completed."
function Pandoc(doc)
  local dir = quarto.project.directory
  local selectors = {}
  for _, file in ipairs(pandoc.system.list_directory(dir)) do
    local chapter = file:match("^([%w-]+)%.qmd$")
    if chapter then
      local f = io.open(pandoc.path.join({ dir, file }), "r")
      if f and ("\n" .. f:read("a")):find("\nTo be completed%.") then
        table.insert(selectors, '#quarto-sidebar a[href$="/' .. chapter .. '.html"]')
      end
      if f then f:close() end
    end
  end
  if #selectors > 0 then
    table.sort(selectors)
    quarto.doc.include_text(
      "in-header",
      "<style>\n" .. table.concat(selectors, ",\n") .. " { opacity: 0.6; }\n</style>"
    )
  end
end
