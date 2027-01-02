-- Hide the comments that control how Air formats R code, such as "# fmt: skip"
-- tests/test-format-comments.R checks this filter
function CodeBlock(block)
  if not block.classes:includes("r") then return nil end
  block.text = ("\n" .. block.text):gsub("\n[ \t]*# fmt: [^\n]*", ""):gsub("^\n", "")
  return block
end
