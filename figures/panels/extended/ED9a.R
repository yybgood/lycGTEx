library(cowplot)
library(magick)
library(ggplot2)

ROOT <- "."

PANEL_DIR <- file.path(ROOT, "fig", "panels")

PNG_FILE <- file.path(
  PANEL_DIR,
  "ExtendedDataFig9a_3D.png"
)

OBJECT_DIR <- file.path(ROOT, "fig", "figure_objects")

dir.create(
  OBJECT_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

if (!file.exists(PNG_FILE)) {
  stop(
    "Intermediate Python-rendered PNG not found: ",
    PNG_FILE,
    "\nRun figures/panels/extended/ED9a.py first."
  )
}

img <- magick::image_read(
  PNG_FILE
)

p_extfig9a <- ggdraw() +
  draw_image(
    img,
    x = 0,
    y = 0,
    width = 1,
    height = 1
  ) +
  theme(
    plot.margin = margin(
      0,
      0,
      0,
      0,
      unit = "pt"
    )
  )

save(
  p_extfig9a,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig9a.RData"
  )
)
