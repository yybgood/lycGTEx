ROOT <- "."
SCRIPT_DIR <- file.path(ROOT, "figures/common")
source(file.path(SCRIPT_DIR, "Fig4_common.R"))

J_FILES <- c(
  "Morphological traits" =
    "data/figures/best_tissue/Morphological.txt",
  "Slaughter traits" =
    "data/figures/best_tissue/Slaughter.txt",
  "Disease resistance traits" =
    "data/figures/best_tissue/disease.txt",
  "Muscle fatty acid composition traits" =
    "data/figures/best_tissue/fatty_acids.txt",
  "Adaptation to fishmeal-free diets" =
    "data/figures/best_tissue/diet.txt"
)

j_data_all <- imap_dfr(
  J_FILES,
  function(path, phenotype) {
    df <- read.table(
      path,
      header = TRUE,
      sep = "\t",
      stringsAsFactors = FALSE
    )
    df$Phenotype <- phenotype
    df
  }
)

j_data_all$negLog10eqtlP <- -log10(j_data_all$eqtlP)
j_data_all$negLog10gwasP <- -log10(j_data_all$gwasP)

j_filtered <- j_data_all %>%
  group_by(
    Phenotype,
    gene,
    trait
  ) %>%
  filter(any(coloc != 0)) %>%
  ungroup()

j_long <- j_filtered %>%
  pivot_longer(
    cols = c(
      "brain",
      "muscle",
      "liver",
      "intestine",
      "splenic",
      "kidney"
    ),
    names_to = "tissues",
    values_to = "presence"
  ) %>%
  filter(presence == 1)

j_n_boot <- 1000

j_tissue_levels <- c(
  "brain",
  "muscle",
  "liver",
  "intestine",
  "splenic",
  "kidney"
)

set.seed(123)

j_bootstrap_res <- j_long %>%
  filter(coloc == 1) %>%
  group_split(Phenotype) %>%
  map_dfr(
    function(dat) {

      pheno <- unique(dat$Phenotype)

      boot_props <- replicate(
        j_n_boot,
        {
          boot_dat <- dat[
            sample(
              seq_len(nrow(dat)),
              replace = TRUE
            ),
          ]

          boot_dat %>%
            count(tissues) %>%
            complete(
              tissues = j_tissue_levels,
              fill = list(n = 0)
            ) %>%
            mutate(
              prop = n / sum(n),
              tissues = factor(
                tissues,
                levels = j_tissue_levels
              )
            ) %>%
            arrange(tissues) %>%
            pull(prop)
        }
      )

      ci_low <- apply(
        boot_props,
        1,
        quantile,
        probs = 0.025
      )

      ci_high <- apply(
        boot_props,
        1,
        quantile,
        probs = 0.975
      )

      tibble(
        Phenotype = pheno,
        tissues = j_tissue_levels,
        ci_low = pmax(0, ci_low),
        ci_high = pmin(1, ci_high)
      )
    }
  )

j_t_map <- c(
  "splenic" = "Spleen",
  "muscle" = "Muscle",
  "liver" = "Liver",
  "brain" = "Brain",
  "intestine" = "Intestine",
  "kidney" = "Kidney"
)

j_target_order <- c(
  "Spleen",
  "Muscle",
  "Liver",
  "Brain",
  "Intestine",
  "Kidney"
)

j_phenotype_order <- names(J_FILES)

j_prop_data <- j_long %>%
  filter(coloc == 1) %>%
  group_by(
    Phenotype,
    tissues
  ) %>%
  summarise(
    coloc_count = n(),
    .groups = "drop"
  ) %>%
  group_by(Phenotype) %>%
  mutate(
    coloc_prop = coloc_count / sum(coloc_count)
  ) %>%
  ungroup() %>%
  left_join(
    j_bootstrap_res,
    by = c(
      "Phenotype",
      "tissues"
    )
  ) %>%
  mutate(
    tissue_name = factor(
      j_t_map[tissues],
      levels = j_target_order
    ),
    Phenotype = factor(
      Phenotype,
      levels = j_phenotype_order
    ),
    SE = (ci_high - ci_low) / 3.92
  )

j_phenotypes <- levels(
  j_prop_data$Phenotype
)

j_tissues <- levels(
  j_prop_data$tissue_name
)

j_pheno_offsets <- setNames(
  seq(
    -0.32,
    0.32,
    length.out = length(j_phenotypes)
  ),
  j_phenotypes
)

j_base_y_max <- j_prop_data %>%
  group_by(tissue_name) %>%
  summarise(
    base_max = max(
      coloc_prop + SE,
      na.rm = TRUE
    ),
    .groups = "drop"
  )

j_pairwise_sig <- expand_grid(
  tissue_name = factor(
    j_tissues,
    levels = j_tissues
  ),
  pheno1 = j_phenotypes,
  pheno2 = j_phenotypes
) %>%
  filter(
    as.numeric(
      factor(
        pheno1,
        levels = j_phenotypes
      )
    ) <
      as.numeric(
        factor(
          pheno2,
          levels = j_phenotypes
        )
      )
  ) %>%
  left_join(
    j_prop_data %>%
      select(
        tissue_name,
        Phenotype,
        prop1 = coloc_prop,
        se1 = SE
      ),
    by = c(
      "tissue_name",
      "pheno1" = "Phenotype"
    )
  ) %>%
  left_join(
    j_prop_data %>%
      select(
        tissue_name,
        Phenotype,
        prop2 = coloc_prop,
        se2 = SE
      ),
    by = c(
      "tissue_name",
      "pheno2" = "Phenotype"
    )
  ) %>%
  filter(
    !is.na(prop1) &
      !is.na(prop2)
  ) %>%
  mutate(
    se_diff = sqrt(
      se1^2 + se2^2
    ),
    z_score = ifelse(
      se_diff == 0,
      0,
      abs(prop1 - prop2) /
        se_diff
    ),
    p_value = 2 * (
      1 - pnorm(z_score)
    ),
    sig_label = case_when(
      p_value < 0.001 ~ "***",
      p_value < 0.01 ~ "**",
      p_value < 0.05 ~ "*",
      TRUE ~ ""
    )
  ) %>%
  filter(sig_label != "") %>%
  left_join(
    j_base_y_max,
    by = "tissue_name"
  )

j_pairwise_sig <- j_pairwise_sig %>%
  group_by(tissue_name) %>%
  arrange(
    tissue_name,
    abs(
      as.numeric(
        factor(
          pheno1,
          levels = j_phenotypes
        )
      ) -
        as.numeric(
          factor(
            pheno2,
            levels = j_phenotypes
          )
        )
    )
  ) %>%
  mutate(
    step = row_number(),
    y_line = base_max +
      step * 0.015,
    x_center = as.numeric(
      tissue_name
    ),
    xmin = x_center +
      j_pheno_offsets[pheno1],
    xmax = x_center +
      j_pheno_offsets[pheno2],
    x_mid = (
      xmin + xmax
    ) / 2
  ) %>%
  ungroup()

j_phenotype_colors <- c(
  "Morphological traits" = "#E64B35",
  "Slaughter traits" = "#4DBBD5",
  "Disease resistance traits" = "#00A087",
  "Muscle fatty acid composition traits" = "#3C5488",
  "Adaptation to fishmeal-free diets" = "#F39B7F"
)

p_j <- ggplot(
  j_prop_data,
  aes(
    x = tissue_name,
    y = coloc_prop,
    fill = Phenotype
  )
) +
  geom_col(
    position = position_dodge(
      width = 0.8
    ),
    colour = "black",
    linewidth = 0.25,
    width = 0.70
  ) +
  geom_errorbar(
    aes(
      ymin = pmax(
        0,
        coloc_prop - SE
      ),
      ymax = coloc_prop + SE
    ),
    position = position_dodge(
      width = 0.8
    ),
    width = 0.18,
    colour = "black",
    linewidth = 0.25
  ) +
  geom_segment(
    data = j_pairwise_sig,
    aes(
      x = xmin,
      xend = xmax,
      y = y_line,
      yend = y_line
    ),
    inherit.aes = FALSE,
    colour = "black",
    linewidth = 0.25
  ) +
  geom_text(
    data = j_pairwise_sig,
    aes(
      x = x_mid,
      y = y_line,
      label = sig_label
    ),
    inherit.aes = FALSE,
    family = FONT_FAMILY,
    size = 5 / ggplot2::.pt,
    vjust = 0.3,
    colour = "black"
  ) +
  scale_fill_manual(
    values = j_phenotype_colors,
    name = NULL
  ) +
  scale_y_continuous(
    labels = percent_format(
      accuracy = 10
    ),
    expand = expansion(
      mult = c(0, 0.22)
    )
  ) +
  labs(
    x = NULL,
    y = "Adjusted colocalization proportion"
  ) +
  theme_ng() +
  theme(
    axis.text.x = element_text(
      size = 5.3
    ),

    legend.position = c(0.985, 0.985),
    legend.justification = c(1, 1),
    legend.direction = "vertical",
    legend.text = element_text(
      size = 4.5
    ),
    legend.key.height = unit(
      1.7,
      "mm"
    ),
    legend.key.width = unit(
      2.3,
      "mm"
    ),
    legend.spacing.y = unit(
      0.15,
      "mm"
    ),
    legend.margin = margin(
      1.5, 1.5, 1.5, 1.5,
      unit = "pt"
    ),
    legend.background = element_rect(
      fill = scales::alpha("white", 0.84),
      colour = NA
    ),
    plot.margin = margin(
      2, 2, 2, 2,
      unit = "pt"
    )
  ) +
  guides(
    fill = guide_legend(
      ncol = 1,
      byrow = TRUE
    )
  )

p_fig4j <- p_j

save(
  p_fig4j,
  file = file.path(OBJECT_DIR, "Fig4j.RData")
)
