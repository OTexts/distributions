-- Start downloading the libraries for the interactive figures as soon as the page opens.
-- Otherwise the browser doesn't ask for them until everything else has loaded.
-- The versions are those used by Quarto, checked by tests/test-preload.R
local libraries = {
  "d3@7.8.5/dist/d3.min.js",
  "@observablehq/plot@0.6.11/dist/plot.umd.min.js",
  "@observablehq/inputs@0.10.6/dist/inputs.min.js",
}

function Pandoc()
  local file = io.open(quarto.doc.input_file, "r")
  if file == nil then return nil end
  local has_figure = file:read("a"):find("{Plot", 1, true)
  file:close()
  if not has_figure then return nil end
  for _, library in ipairs(libraries) do
    quarto.doc.include_text(
      "in-header",
      '<link rel="preload" as="script" href="https://cdn.jsdelivr.net/npm/' .. library .. '">'
    )
  end
end
