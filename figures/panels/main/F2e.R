ROOT <- "."
SCRIPT_DIR <- file.path(ROOT, "figures/common")
source(file.path(SCRIPT_DIR, "Fig2_common.R"))

DIR_E <- "data/figures/spleen_validation/"
E_FILE_1 <- file.path(DIR_E, "2.82to677.residual.txt")
E_FILE_2 <- file.path(DIR_E, "2.677to82.residual.txt")

data1_e <- read.table(E_FILE_1, header = FALSE)
data2_e <- read.table(E_FILE_2, header = FALSE)

df1_e <- data.frame(value = data1_e[[4]])
df2_e <- data.frame(value = data2_e[[4]])

q1_e <- qvalue(df1_e$value)
q2_e <- qvalue(df2_e$value)

pi1_1_e <- 1 - q1_e$pi0
pi1_2_e <- 1 - q2_e$pi0

label_e1 <- sprintf("pi[1] == %.3f", pi1_1_e)
label_e2 <- sprintf("pi[1] == %.3f", pi1_2_e)

build_e_hist <- function(df, label_pi1, subtitle) {
  ggplot(df, aes(x = value)) +
    geom_histogram(
      binwidth = 0.03,
      fill = "grey72",
      colour = "white",
      linewidth = 0.15,
      boundary = 0
    ) +
    annotate(
      "text",
      x = 0.5,
      y = Inf,
      label = label_pi1,
      parse = TRUE,
      vjust = 1.5,
      hjust = 0.5,
      family = FONT_FAMILY,
      size = FS_ANNOT / ggplot2::.pt
    ) +
    scale_x_continuous(
      limits = c(0, 1),
      breaks = c(0, 0.25, 0.50, 0.75, 1.00),
      expand = expansion(mult = c(0, 0.04))
    ) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.04))) +
    labs(
      title = paste0("Spleen\n", subtitle),
      x = "Nominal P-value",
      y = "Number of cis-eQTL"
    ) +
    theme_ng() +
    theme(
      plot.title.position = "plot",
      plot.title = element_text(
        family = FONT_FAMILY,
        size = FS_AXIS_TITLE - 0.5,
        hjust = 0.5,
        face = "plain",
        lineheight = 0.95
      ),
      plot.margin = margin(4, 9, 2, 5, unit = "pt")
    )
}

p_e1 <- build_e_hist(
  df1_e,
  label_e1,
  "Validation\n(in Discovery)"
)

p_e2 <- build_e_hist(
  df2_e,
  label_e2,
  "Discovery\n(in Validation)"
)

p_e <- plot_grid(
  p_e1,
  p_e2,
  nrow = 1,
  rel_widths = c(1, 1),
  align = "hv",
  axis = "tblr"
)

p_fig2e <- p_e

save(
  p_fig2e,
  file = file.path(OBJECT_DIR, "Fig2e.RData")
)
