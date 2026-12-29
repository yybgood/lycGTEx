ROOT <- "."
SCRIPT_DIR <- file.path(ROOT, "figures/common")
source(file.path(SCRIPT_DIR, "Fig1_common.R"))

A_FILE <- "data/assets/Fig1a/anew_91_414.png"

a_img <- magick::image_read(A_FILE)

p_a <- ggdraw() +
  draw_image(a_img, x = 0, y = 0, width = 1, height = 1)

p_fig1a <- p_a

save(
  p_fig1a,
  file = file.path(OBJECT_DIR, "Fig1a.RData")
)
