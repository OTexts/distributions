set.seed(1967)
library(otexts)
library(distributional)
setup_book()
source(here::here("R/book.R"))

# Readers see code that downloads the data
local({
  source_hook <- knitr::knit_hooks$get("source")
  knitr::knit_hooks$set(source = \(x, options) source_hook(download_data(x), options))
})
