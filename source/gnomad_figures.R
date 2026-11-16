# gnomad_figures.R
# Figure 1: ACMG-gene variants (>= 2 ClinVar stars) observed in each gnomAD v4 ancestry group
# Figure 3: ClinVar classification x ancestry group heatmap (color = % of the group's observed
#           variants, numbers = raw counts)
# Also prints the numbers used in Preliminary Results.

library(tidyverse)   # install.packages("tidyverse") if needed
library(scales)

# setwd("~/clinvardata")   # <- change to the folder that holds gnomad_results.csv

df <- read_csv("gnomad_results.csv", show_col_types = FALSE)

# ---- Quick checks ------------------------------------------------------------
cat("\nRows:", nrow(df), "\n")
print(table(df$Group, useNA = "ifany"))
print(table(df$Category, useNA = "ifany"))
print(table(df$Low_penetrance, useNA = "ifany"))

# ---- Ancestry groups (ordered by gnomAD v4 sample size) ----------------------
anc <- tibble(
  code  = c("nfe", "sas", "afr", "amr", "eas"),
  label = c("European", "South Asian", "African/African American",
            "Admixed American", "East Asian")
)

long <- df %>%
  select(Group, Category, rs = `RS# (dbSNP)`, ends_with("_af")) %>%
  pivot_longer(ends_with("_af"), names_to = "code", values_to = "af") %>%
  mutate(code = str_remove(code, "_af")) %>%
  left_join(anc, by = "code") %>%
  mutate(label = factor(label, levels = anc$label),
         hfe   = as.character(rs) %in% "1800562")   # low-penetrance HFE variant

# "Observed" = at least one allele seen in that group
obs <- long %>% filter(!is.na(af), af > 0)

# ---- Figure 1: observed variants per group -----------------------------------
fig1_data <- obs %>%
  count(label) %>%
  mutate(pct = n / nrow(df),
         bar = if_else(label == "European", "European", "Other"))

p1 <- ggplot(fig1_data, aes(label, n, fill = bar)) +
  geom_col(width = 0.7, show.legend = FALSE) +
  geom_text(aes(label = paste0(comma(n), "\n(", percent(pct, accuracy = 0.1), ")")),
            vjust = -0.3, size = 3, lineheight = 0.9) +
  scale_fill_manual(values = c(European = "#3E4C59", Other = "#9AA5B1")) +
  scale_x_discrete(labels = label_wrap(12)) +
  scale_y_continuous(labels = comma, expand = expansion(mult = c(0, 0.2))) +
  labs(x = NULL, y = "Variants observed in gnomAD v4") +
  theme_classic(base_size = 10)

# ---- Figure 3: classification x ancestry heatmap ------------------------------
cat_pref   <- c("Pathogenic", "Likely pathogenic", "VUS", "Likely benign", "Benign")
cats       <- unique(obs$Category)
cat_levels <- c(intersect(cat_pref, cats), setdiff(cats, cat_pref))

# Color = classification, chosen to be safe for red-green color blindness:
# red = pathogenic, purple = VUS, blue = benign. Shading = % of the group's observed variants.
class_col <- function(x) {
  case_when(str_detect(x, regex("pathogenic", ignore_case = TRUE)) ~ "#B2182B",
            str_detect(x, regex("benign",     ignore_case = TRUE)) ~ "#2166AC",
            TRUE ~ "#7B3294")
}
shade <- function(base, t) {
  unname(mapply(function(b, a) rgb(colorRamp(c("white", b))(a), maxColorValue = 255), base, t))
}

heat <- obs %>%
  count(label, Category) %>%
  complete(label, Category, fill = list(n = 0)) %>%
  group_by(label) %>%
  mutate(pct = n / sum(n)) %>%
  ungroup() %>%
  mutate(tint     = sqrt(pct / max(pct)),
         fill     = shade(class_col(Category), tint),
         Category = factor(Category, levels = rev(cat_levels)))

p3 <- ggplot(heat, aes(label, Category)) +
  geom_tile(aes(fill = fill), color = "white", linewidth = 0.8) +
  geom_text(aes(label = comma(n), color = tint > 0.6), size = 3, show.legend = FALSE) +
  scale_fill_identity() +
  scale_color_manual(values = c(`TRUE` = "white", `FALSE` = "#2B2B2B")) +
  scale_x_discrete(position = "top", labels = label_wrap(12)) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 10) +
  theme(panel.grid = element_blank())

dir.create("figures", showWarnings = FALSE)
ggsave("figures/fig1_observed_variants.png", p1, width = 4.6, height = 3.0, dpi = 300)
ggsave("figures/fig3_heatmap.png",           p3, width = 6.5, height = 3.2, dpi = 300)

# ---- Numbers for Preliminary Results ------------------------------------------
cat("\n--- Observed variants per group (and % of all variants) ---\n")
print(fig1_data %>% select(label, n, pct))

cat("\n--- Fold gap in observed variants vs European ---\n")
print(fig1_data %>%
        mutate(fold_vs_european = n[label == "European"] / n) %>%
        select(label, fold_vs_european))

cat("\n--- Share of observed variants by P/LP, VUS, B/LB ---\n")
print(obs %>% count(label, Group) %>%
        group_by(label) %>% mutate(share = n / sum(n)) %>% ungroup() %>%
        select(-n) %>% pivot_wider(names_from = Group, values_from = share))

cat("\n--- Ratio of observed variants, European / each group, by category ---\n")
print(obs %>% count(label, Category) %>%
        pivot_wider(names_from = label, values_from = n, values_fill = 0) %>%
        mutate(across(-c(Category, European), ~ European / .x, .names = "ratio_{.col}")) %>%
        select(Category, starts_with("ratio_")))

burden <- function(d) {
  d %>%
    group_by(label, Group) %>%
    summarise(exp_alleles = 2 * sum(af, na.rm = TRUE), .groups = "drop") %>%
    pivot_wider(names_from = Group, values_from = exp_alleles) %>%
    mutate(vus_to_plp = VUS / `P/LP`)
}
cat("\n--- Expected alleles per person and VUS : P/LP ratio (all variants) ---\n")
print(burden(long))
cat("\n--- Same, without the HFE rs1800562 variant ---\n")
print(burden(filter(long, !hfe)))
