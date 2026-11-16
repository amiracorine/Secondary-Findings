# make_figures.R
#
# Makes two figures from gnomad_results.csv (the output of gnomad_lookup.py):
#
#   Figure 1: how many ACMG, 2+ star variants are observed in gnomAD in each
#             ancestry group (European, African/African American, Admixed American)
#   Figure 2: the same counts split by classification
#
# A variant counts as "observed" in an ancestry group when at least one allele
# of it was seen in that group (allele count > 0).
#
# One-time setup, in R:   install.packages("tidyverse")
# Run, in the terminal:   Rscript make_figures.R
#
# Output (in a folder called figures):
#   fig1_ancestry_counts.png / .pdf and fig1_data.csv
#   fig2_by_category.png / .pdf and fig2_data.csv

library(tidyverse)
library(scales)

# ---------------------------------------------------------------
# SETTINGS
# ---------------------------------------------------------------

INPUT   <- "gnomad_results.csv"
OUT_DIR <- "figures"

# TRUE = show only the 5 standard categories (drops the two combined ClinVar
# labels, "Pathogenic/Likely pathogenic" and "Benign/Likely benign").
# FALSE = show those two combined labels as their own categories too.
DROP_COMBINED <- FALSE

# Okabe-Ito colors: easy to tell apart, including for colorblind readers
COLORS <- c(
  "European (non-Finnish)"   = "#0072B2",
  "African/African American" = "#D55E00",
  "Admixed American"         = "#009E73"
)
ANCESTRY_ORDER <- names(COLORS)

# gnomAD code -> label
POPS <- c(
  nfe = "European (non-Finnish)",
  afr = "African/African American",
  amr = "Admixed American"
)

CAPTION <- paste(
  "Source: ClinVar (GRCh38, 2+ star review) matched to gnomAD v4.",
  "ACMG SF v3.3 genes (84).",
  "Observed = at least 1 allele seen in that ancestry group.",
  "gnomAD has far more European samples, so counts reflect sample size as well as genetic diversity."
)

dir.create(OUT_DIR, showWarnings = FALSE)

# ---------------------------------------------------------------
# Load and prepare
# ---------------------------------------------------------------

df <- read_csv(INPUT, col_types = cols(.default = col_character()))

# Blank cells become NA; the count columns become numbers
df <- df %>%
  mutate(across(ends_with("_ac"), ~ suppressWarnings(as.numeric(.x))))

# Warn if the input is the trimmed sample, because the VUS and B/LB bars
# would then be capped at 2,000 variants and the comparison would be misleading.
n_vus <- sum(df$Group == "VUS", na.rm = TRUE)
n_blb <- sum(df$Group == "B/LB", na.rm = TRUE)
if (n_vus == 2000 || n_blb == 2000) {
  message("WARNING: VUS or B/LB has exactly 2,000 rows, so this looks like the ",
          "sampled input. Those bars are capped. Run the full lookup first.")
}

CATEGORY_ORDER <- c(
  "Pathogenic",
  "Pathogenic/Likely pathogenic",
  "Likely pathogenic",
  "VUS",
  "Likely benign",
  "Benign/Likely benign",
  "Benign"
)
if (DROP_COMBINED) {
  CATEGORY_ORDER <- setdiff(
    CATEGORY_ORDER,
    c("Pathogenic/Likely pathogenic", "Benign/Likely benign")
  )
}

df <- df %>%
  filter(Category %in% CATEGORY_ORDER) %>%
  mutate(Category = factor(Category, levels = CATEGORY_ORDER))

# One row per variant x ancestry, with a TRUE/FALSE for "observed"
seen_long <- df %>%
  select(Category, ends_with("_ac")) %>%
  pivot_longer(ends_with("_ac"), names_to = "pop", values_to = "ac") %>%
  mutate(
    pop      = sub("_ac$", "", pop),
    Ancestry = factor(unname(POPS[pop]), levels = ANCESTRY_ORDER),
    seen     = !is.na(ac) & ac > 0
  )

# ---------------------------------------------------------------
# A shared look for both figures
# ---------------------------------------------------------------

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
# Figure 1: variants observed in each ancestry group
# ---------------------------------------------------------------

total_variants <- nrow(df)

fig1_data <- seen_long %>%
  group_by(Ancestry) %>%
  summarise(n = sum(seen), .groups = "drop") %>%
  mutate(pct = n / total_variants)

eur <- fig1_data$n[fig1_data$Ancestry == "European (non-Finnish)"]
afr <- fig1_data$n[fig1_data$Ancestry == "African/African American"]
amr <- fig1_data$n[fig1_data$Ancestry == "Admixed American"]

fig1 <- ggplot(fig1_data, aes(Ancestry, n, fill = Ancestry)) +
  geom_col(width = 0.68, show.legend = FALSE) +
  geom_text(
    aes(label = paste0(comma(n), "\n(", percent(pct, accuracy = 0.1), ")")),
    vjust = -0.4, size = 4.2, fontface = "bold", lineheight = 0.95, colour = "grey15"
  ) +
  scale_fill_manual(values = COLORS) +
  scale_x_discrete(labels = label_wrap(14)) +
  scale_y_continuous(labels = comma, expand = expansion(mult = c(0, 0.2))) +
  labs(
    title    = "Variant data volume differs sharply by ancestry",
    subtitle = str_wrap(sprintf(
      "European ancestry has %.1fx as many observed variants as African/African American and %.1fx as many as Admixed American",
      eur / afr, eur / amr
    ), 75),
    x = NULL,
    y = "ACMG variants observed in gnomAD",
    caption = str_wrap(paste0(CAPTION, " Percent = share of all ", comma(total_variants),
                              " variants in the dataset."), 105)
  ) +
  theme_proposal()

save_fig(fig1, "fig1_ancestry_counts", 8, 5.8)
write_csv(fig1_data, file.path(OUT_DIR, "fig1_data.csv"))

# ---------------------------------------------------------------
# Figure 2: the same counts split by classification
# ---------------------------------------------------------------

fig2_data <- seen_long %>%
  group_by(Category, Ancestry) %>%
  summarise(n = sum(seen), .groups = "drop")

# European-to-African/African American ratio of observed variants for one category
eur_afr_ratio <- function(cat) {
  eur <- fig2_data$n[fig2_data$Category == cat & fig2_data$Ancestry == "European (non-Finnish)"]
  afr <- fig2_data$n[fig2_data$Category == cat & fig2_data$Ancestry == "African/African American"]
  eur / afr
}

fig2 <- ggplot(fig2_data, aes(Category, n, fill = Ancestry)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.74) +
  geom_text(
    aes(label = comma(n)),
    position = position_dodge(width = 0.8),
    angle = 90, hjust = -0.15, vjust = 0.5, size = 3, colour = "grey25"
  ) +
  scale_fill_manual(values = COLORS, breaks = ANCESTRY_ORDER) +
  scale_x_discrete(labels = function(x) str_wrap(str_replace_all(x, "/", " / "), 14)) +
  scale_y_continuous(labels = comma, expand = expansion(mult = c(0, 0.2))) +
  guides(fill = guide_legend(nrow = 1)) +
  labs(
    title    = str_wrap("The ancestry gap is widest for pathogenic variants and nearly disappears for benign ones", 70),
    subtitle = str_wrap(sprintf(
      "European-to-African/African American ratio of observed variants: %.1fx for Pathogenic, %.1fx for VUS, %.1fx for Benign",
      eur_afr_ratio("Pathogenic"), eur_afr_ratio("VUS"), eur_afr_ratio("Benign")
    ), 100),
    x = NULL,
    y = "ACMG variants observed in gnomAD",
    caption = str_wrap(CAPTION, 150)
  ) +
  theme_proposal()

save_fig(fig2, "fig2_by_category", 11, 6.2)
write_csv(fig2_data, file.path(OUT_DIR, "fig2_data.csv"))

message("Saved figures and data tables to the '", OUT_DIR, "' folder")
print(fig1_data)
print(fig2_data, n = Inf)
