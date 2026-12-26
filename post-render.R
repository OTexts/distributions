# Tidy the HTML and compress the figures (run by Quarto after rendering)
otexts::post_render()

# Leave unwritten chapters out of the buttons at the bottom of each page
source(here::here("R/navigation.R"))
skip_unwritten_chapters()
