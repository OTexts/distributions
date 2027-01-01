-- Link every mention of a distribution by name to its chapter, unless it is already
-- linked, is in its own chapter, or is in a heading or in bold. The names are those in
-- data/distributions, and the variants below. To prevent a link, write [Poisson]{.no-link}.
-- tests/test-names.R checks this filter

-- Distributions described in part of a chapter, or whose chapter is only planned (links.lua
-- removes the link until it is written). The first letter can be upper or lower case
local variants = {
  ["Asymmetric Laplace"] = "laplace.qmd#asymmetric",
  ["Beta prime"] = "beta-prime.qmd",
  ["Bivariate Normal"] = "multivariate-normal.qmd",
  ["Compound Poisson"] = "convolved.qmd#random-sums",
  ["Discrete Uniform"] = "discrete-uniform.qmd",
  ["Generalised Gamma"] = "generalised-gamma.qmd",
  ["Generalised Inverse Gaussian"] = "inverse-gaussian.qmd#generalised",
  ["Generalised lambda"] = "quantile-functions.qmd#generalised-lambda",
  ["Generalised Logistic"] = "logistic.qmd#generalised",
  ["Generalised Normal"] = "generalised-normal.qmd",
  ["Half-Cauchy"] = "cauchy.qmd#half-cauchy",
  ["Half-Logistic"] = "logistic.qmd#half-logistic",
  ["Inverse Chi-squared"] = "inverse-gamma.qmd#scaled-inverse-chi-squared",
  ["Inverse Exponential"] = "inverse-gamma.qmd#inverse-exponential",
  ["Log-logistic"] = "burr.qmd#log-logistic",
  ["Logit-Normal"] = "beta.qmd#variations",
  ["Log-uniform"] = "uniform.qmd#log-uniform",
  ["Metalog"] = "quantile-functions.qmd#metalog",
  ["Multivariate Cauchy"] = "multivariate-t.qmd#cauchy",
  ["Multivariate Hypergeometric"] = "multivariate-hypergeometric.qmd",
  ["Negative Hypergeometric"] = "hypergeometric.qmd#negative-hypergeometric",
  ["Negative Multinomial"] = "multinomial.qmd#negative-multinomial",
  ["Noncentral Chi-squared"] = "chi-squared.qmd#noncentral",
  ["Noncentral F"] = "f.qmd#noncentral",
  ["Noncentral Hypergeometric"] = "hypergeometric.qmd#noncentral",
  ["Noncentral *t*"] = "student-t.qmd#noncentral",
  ["Pareto type I"] = "pareto.qmd#type-i",
  ["Pareto type II"] = "pareto.qmd",
  ["Poisson binomial"] = "binomial.qmd#poisson-binomial",
  ["Rectified Normal"] = "inflated.qmd#rectified",
  ["Reversed Weibull"] = "generalised-extreme-value.qmd#reversed-weibull",
  ["Tukey lambda"] = "quantile-functions.qmd#tukey-lambda",
  ["Wakeby"] = "quantile-functions.qmd#wakeby",
  ["Zero-inflated Poisson"] = "inflated.qmd#counts",
  ["Zero-inflated Negative Binomial"] = "inflated.qmd#counts",
}

-- Linked only when followed by "distribution", as they are also surnames or symbols
local with_distribution = {
  ["Dagum"] = "burr.qmd#dagum",
  ["Erlang"] = "gamma.qmd",
  ["F"] = "f.qmd",
  ["Fréchet"] = "generalised-extreme-value.qmd#frechet",
  ["Gaussian"] = "normal.qmd",
  ["Lévy"] = "inverse-gamma.qmd#levy",
  ["Maxwell"] = "chi-squared.qmd#maxwell",
  ["Rayleigh"] = "weibull.qmd#rayleigh",
  ["Voigt"] = "cauchy.qmd#voigt",
  ["Wald"] = "inverse-gaussian.qmd#wald",
  ["*t*"] = "student-t.qmd",
}

local function set(words)
  local result = {}
  for word in words:gmatch("%S+") do result[word] = true end
  return result
end

-- A name followed by one of these is something else, such as the exponential family,
-- a Poisson process or a person
local not_before = set([[
  family families function functions integral process processes numbers coefficient
  coefficients regression test tests statistic statistics plot series growth
  did had was showed used gave derived introduced published wrote found
]])

-- A name after one of these is a different distribution, unless it is in the tables above
local not_after = set([[
  asymmetric continuous discrete folded generalised inverse inverted matrix multivariate
  negative noncentral reciprocal reversed
]])

-- These are also surnames, so aren't linked after a first name
local surnames = set("Bernoulli Burr Cauchy Dirichlet Gumbel Laplace Pareto Poisson Tweedie Weibull")
local first_names = set("Jacob Daniel Nicolaus Irving Augustin-Louis Lejeune Emil Julius Pierre-Simon Vilfredo Denis Maurice Waloddi")

local dir = quarto and quarto.project.directory or "."

-- names[text] = { target, needs "distribution" }
local names = {}
local longest = 1
local function add(name, target, needs_distribution)
  names[name] = { target = target, needs_distribution = needs_distribution }
  longest = math.max(longest, select(2, name:gsub(" ", "")) + 1)
end
for name, target in pairs(variants) do
  add(name, target)
  add(name:sub(1, 1):lower() .. name:sub(2), target)
end
for name, target in pairs(with_distribution) do add(name, target, true) end
-- These replace any variants which now have their own chapter
for _, file in ipairs(pandoc.system.list_directory(pandoc.path.join({ dir, "data", "distributions" }))) do
  local chapter = file:match("^([%w-]+)%.yml$")
  if chapter then
    local f = assert(io.open(pandoc.path.join({ dir, "data", "distributions", file }), "r"))
    local name = f:read("a"):match("\nname: ([^\n]+)")
    f:close()
    if chapter == "g-and-h" then chapter = "g-and-k" end -- they share a chapter
    add(name, chapter .. ".qmd")
  end
end

local input = quarto and quarto.doc.input_file or PANDOC_STATE.input_files[1] or ""
local this_chapter = pandoc.path.filename(input)

-- The text of an inline, with any punctuation before and after it
local function split(el)
  if el == nil then return "", "", "" end
  if el.t == "Emph" and #el.content == 1 and el.content[1].text == "t" then
    return "", "*t*", ""
  end
  if el.t ~= "Str" then return "", "", "" end
  -- Only the name is linked in "a Gamma(2, 1) distribution"
  local name, parameters = el.text:match("^(%a[%w-]*)(%(%d.*)$")
  if name then return "", name, parameters end
  local before, text, after = el.text:match("^([%(%[]*)(.-)([%.,;:!%?%)%]]*)$")
  return before, (text:gsub("’", "'")), after
end

local function is_space(el) return el ~= nil and (el.t == "Space" or el.t == "SoftBreak") end

-- The longest name starting at position i, and the position of its last word
local function find_name(inlines, i)
  local before, text, after = split(inlines[i])
  local found, last
  local j = i
  for n = 1, longest do
    if text == "" then break end
    if names[text] then found, last = text, j end
    if after ~= "" or not is_space(inlines[j + 1]) then break end
    local opening, word
    opening, word, after = split(inlines[j + 2])
    if opening ~= "" or word == "" then break end
    text = text .. " " .. word
    j = j + 2
  end
  return found, last, before
end

local function Inlines(inlines)
  local result = pandoc.Inlines({})
  local previous = ""
  local i = 1
  while i <= #inlines do
    local name, last, before = find_name(inlines, i)
    if name == nil then
      if not is_space(inlines[i]) then
        local _, text, after = split(inlines[i])
        previous = after == "" and text or ""
      end
      result:insert(inlines[i])
      i = i + 1
    else
      local _, _, after = split(inlines[last])
      local following = ""
      local following_after = ""
      if after == "" and is_space(inlines[last + 1]) then
        _, following, following_after = split(inlines[last + 2])
      end
      local distribution = following == "distribution" or following == "distributions"
      if distribution then
        last = last + 2
        after = following_after
      end
      local entry = names[name]
      local skip = entry.target:match("^[^#]+") == this_chapter
        or (entry.needs_distribution and not distribution)
        or not_before[following]
        or not_after[previous:lower()]
        or (surnames[name] and first_names[previous])
      if skip then
        for j = i, last do result:insert(inlines[j]) end
      else
        local content = pandoc.Inlines({})
        for j = i, last do content:insert(inlines[j]:clone()) end
        if content[1].t == "Str" then content[1].text = content[1].text:sub(#before + 1) end
        local final = content[#content]
        if final.t == "Str" then final.text = final.text:sub(1, #final.text - #after) end
        if before ~= "" then result:insert(pandoc.Str(before)) end
        result:insert(pandoc.Link(content, entry.target))
        if after ~= "" then result:insert(pandoc.Str(after)) end
      end
      previous = ""
      i = last + 1
    end
  end
  return result
end

local function leave(el) return el, false end

return {
  {
    traverse = "topdown",
    Inlines = Inlines,
    Header = leave,
    Link = leave,
    Strong = leave,
    Emph = leave,
    Cite = leave,
    Span = function(el)
      if el.classes:includes("no-link") then return el, false end
    end,
    Div = function(el)
      -- Quarto's own text for the sidebar and page navigation
      if el.identifier:match("^quarto%-") then return el, false end
    end,
  },
}
