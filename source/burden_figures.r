library(ggplot2)

# 1. Load the table from the burden script
d <- read.csv("acmg_per_person_burden_table.csv")

# 2. Friendly labels, in the same order as Figures 1 and 3
labels <- c(nfe = "European\n(non-Finnish)",
            afr = "African/African\nAmerican",
            amr = "Admixed\nAmerican",
            sas = "South Asian",
            eas = "East Asian")
d$Group <- factor(labels[d$Ancestry_Group], levels = labels)

# 3. Colors: blue, orange, pink, gold, purple
cols <- setNames(c("#2E7CC4", "#E8833A", "#D6478C", "#E3B02F", "#7B4FB5"), labels)

# 4. Text shown above each bar
d$lab <- sprintf("%.3f\n(%s variants)", d$Per_Person_Burden,
                 format(d$PLP_Variants_Found_In_Group, big.mark = ","))

# 5. Plot
p <- ggplot(d, aes(Group, Per_Person_Burden, fill = Group)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = lab), vjust = -0.4, size = 4.6,
            fontface = "bold", lineheight = 0.95, colour = "#2A1A3F") +
  scale_fill_manual(values = cols, guide = "none") +
  scale_y_continuous(limits = c(0, max(d$Per_Person_Burden) * 1.22),
                     expand = c(0, 0)) +
  labs(
    title = "Figure 4: Expected P/LP burden per person by ancestry",
    subtitle = "Burden = 2 \u00d7 sum of allele frequencies across P/LP variants in the 84 ACMG genes",
    x = NULL,
    y = "Expected P/LP alleles per person",
    caption = "Source: ClinVar (GRCh38, 2+ star review) matched to gnomAD v4. ACMG SF v3.3 genes (84).\nVariants in parentheses = P/LP variants with at least 1 allele seen in that group."
  ) +
  theme_minimal(base_size = 15) +
  theme(
    plot.title = element_text(face = "bold", size = 20, colour = "#2A1A3F"),
    plot.subtitle = element_text(colour = "#5B4A70", margin = margin(b = 12)),
    plot.caption = element_text(colour = "#5B4A70", hjust = 0, size = 11),
    axis.text.x = element_text(face = "bold", colour = "#2A1A3F"),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    plot.background = element_rect(fill = "white", colour = NA),
    plot.margin = margin(15, 20, 10, 15)
  )

print(p)
ggsave("fig4_plp_burden.png", p, width = 10, height = 6.5, dpi = 300, bg = "white")
