-- Chapters are linked with [text](chapter.qmd) whether or not they have been
-- written. Until a chapter exists, show the text without a link.
-- tests/test-links.R checks that each chapter is at least planned.
function Link(link)
  local chapter = link.target:match("^([%w-]+%.qmd)")
  if chapter == nil then return nil end
  local file = io.open(pandoc.path.join({ quarto.project.directory, chapter }), "r")
  if file == nil then return link.content end
  file:close()
end
