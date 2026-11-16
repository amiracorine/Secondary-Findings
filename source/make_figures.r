library(tidyverse)
library(scales)

# ---------------------------------------------------------------
# SETTINGS
# ---------------------------------------------------------------

INPUT   <- "gnomad_results.csv"
OUT_DIR <- "figures"

# Colorblind-friendly Okabe-Ito palette for Figure 1
COLORS <- c(
  "European (non-Finnish)"   = "#0072B2",
  "African/African American" = "#D55E00",
  "Admixed American"         = "#009E73",
  "South Asian"              = "#E69F00",
  "East Asian"               = "#CC79A7"
)
ANCESTRY_ORDER <- names(COLORS)

POPS <- c(
  nfe = "European (non-Finnish)",
  afr = "African/African American",
  amr = "Admixed American",
  sas = "South Asian",
  eas = "East Asian"
)

CAPTION <- paste(
  "Source: ClinVar (GRCh38, 2+ star review) matched to gnomAD v4.",
  "ACMG SF v3.3 genes (84).",
  "Observed = at least 1 allele seen in that ancestry group."
)

dir.create(OUT_DIR, showWarnings = FALSE)

# ---------------------------------------------------------------
# Load and prepare data
# ---------------------------------------------------------------

df <- read_csv(INPUT, col_types = cols(.default = col_character()))

df <- df %>%
  mutate(across(ends_with("_ac"), ~ suppressWarnings(as.numeric(.x))))

CATEGORY_ORDER <- c(
  "Pathogenic",
  "Pathogenic/Likely pathogenic",
  "Likely pathogenic",
  "VUS",
  "Likely benign",
  "Benign/Likely benign",
  "Benign"
)

df <- df %>%
  filter(Category %in% CATEGORY_ORDER) %>%
  mutate(Category = factor(Category, levels = CATEGORY_ORDER))

seen_long <- df %>%
  select(Category, ends_with("_ac")) %>%
  pivot_longer(ends_with("_ac"), names_to = "pop", values_to = "ac") %>%
  mutate(
    pop      = sub("_ac$", "", pop),
    Ancestry = factor(unname(POPS[pop]), levels = ANCESTRY_ORDER),
    seen     = !is.na(ac) & ac > 0
  )

# Theme helper
theme_proposal <- function(base_size = 13) {
  theme_minimal(base_size = base_size) +
    theme(
      plot.title.position   = "plot",
      plot.caption.position = "plot",
      plot.title    = element_text(face = "bold", size = rel(1.35), margin = margin(b = 4)),
      plot.subtitle = element_text(colour = "grey30", margin = margin(b = 14)),
      plot.caption  = element_text(colour = "grey45", size = rel(0.7), hjust = 0,
                                    margin = margin(t = 12)),
      panel.grid.major.x = element_blank(),
      panel.grid.minor   = element_blank(),
      panel.grid.major.y = element_line(colour = "grey88", linewidth = 0.4),
      axis.text.x  = element_text(face = "bold", colour = "grey20"),
      axis.title.y = element_text(colour = "grey30", margin = margin(r = 8)),
      legend.position      = "top",
      legend.justification = "left",
      legend.title         = element_blank(),
      plot.margin = margin(16, 20, 12, 16)
    )
}

save_fig <- function(plot, name, w, h) {
  ggsave(file.path(OUT_DIR, paste0(name, ".png")), plot,
         width = w, height = h, dpi = 300, bg = "white")
  ggsave(file.path(OUT_DIR, paste0(name, ".pdf")), plot,
         width = w, height = h)
}

# ---------------------------------------------------------------
# Figure 1: Overall 5-group counts
# ---------------------------------------------------------------

total_variants <- nrow(df)

fig1_data <- seen_long %>%
  group_by(Ancestry) %>%
  summarise(n = sum(seen), .groups = "drop") %>%
  mutate(pct = n / total_variants)

fig1 <- ggplot(fig1_data, aes(Ancestry, n, fill = Ancestry)) +
  geom_col(width = 0.68, show.legend = FALSE) +
  geom_text(
    aes(label = paste0(comma(n), "\n(", percent(pct, accuracy = 0.1), ")")),
    vjust = -0.4, size = 3.8, fontface = "bold", lineheight = 0.95, colour = "grey15"
  ) +
  scale_fill_manual(values = COLORS) +
  scale_x_discrete(labels = label_wrap(14)) +
  scale_y_continuous(labels = comma, expand = expansion(mult = c(0, 0.25))) +
  labs(
    title    = "Variant data volume differs sharply by ancestry",
    subtitle = "Comparison of observed ACMG variants across all 5 major continental groups in gnomAD v4",
    x = NULL,
    y = "ACMG variants observed in gnomAD",
    caption = str_wrap(paste0(CAPTION, " Percent = share of all ", comma(total_variants),
                              " variants in the dataset."), 105)
  ) +
  theme_proposal()

save_fig(fig1, "fig1_ancestry_counts", 9, 5.8)
write_csv(fig1_data, file.path(OUT_DIR, "fig1_data.csv"))

# ---------------------------------------------------------------
# Figure 3: Heatmap with Viridis Palette (Purple to Blue to Green to Yellow)
# ---------------------------------------------------------------

fig3_data <- seen_long %>%
  group_by(Category, Ancestry) %>%
  summarise(
    total = n(),
    observed = sum(seen),
    detection_rate = (observed / total) * 100,
    .groups = "drop"
  )

fig3 <- ggplot(fig3_data, aes(x = Ancestry, y = Category, fill = detection_rate)) +
  geom_tile(color = "white", linewidth = 1) +
  geom_text(aes(label = sprintf("%.1f%%", detection_rate)), color = "white", size = 4, fontface = "bold") +
  scale_fill_viridis_c(option = "viridis", name = "Detection Rate (%)") + # Matches your reference purple-blue-green-yellow scale
  theme_minimal(base_size = 13) +
  labs(
    title    = "Figure 3: Variant Detection Rate Heatmap by Ancestry and Clinical Classification",
    subtitle = "Percentage of ACMG variants observed (allele count > 0) per category",
    x = NULL,
    y = NULL,
    caption = str_wrap(CAPTION, 150)
  ) +
  theme(
    plot.title.position   = "plot",
    plot.caption.position = "plot",
    plot.title    = element_text(face = "bold", size = rel(1.25), margin = margin(b = 4)),
    plot.subtitle = element_text(colour = "grey30", margin = margin(b = 14)),
    axis.text.x   = element_text(face = "bold", colour = "grey20", angle = 20, hjust = 1),
    axis.text.y   = element_text(face = "bold", colour = "grey20"),
    panel.grid    = element_blank(),
    plot.margin   = margin(16, 20, 12, 16)
  )

save_fig(fig3, "fig3_heatmap", 10, 6)
write_csv(fig3_data, file.path(OUT_DIR, "fig3_data.csv"))

message("Saved Figure 1 and Figure 3 successfully to the '", OUT_DIR, "' folder!")
