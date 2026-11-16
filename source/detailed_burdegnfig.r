library(ggplot2)

d <- read.csv("acmg_per_gene_burden_table.csv")

labels <- c(nfe = "European (non-Finnish)", afr = "African/African American",
            amr = "Admixed American", sas = "South Asian", eas = "East Asian")
d$Group <- factor(labels[d$Ancestry_Group], levels = labels)
cols <- setNames(c("#2E7CC4", "#E8833A", "#D6478C", "#E3B02F", "#7B4FB5"), labels)

# Order genes by total burden across all groups
tot <- aggregate(Per_Person_Burden ~ Gene, d, sum)
d$Gene <- factor(d$Gene, levels = tot$Gene[order(tot$Per_Person_Burden)])

theme_fig <- theme_minimal(base_size = 15) +
  theme(plot.title = element_text(face = "bold", size = 20, colour = "#2A1A3F"),
        plot.subtitle = element_text(colour = "#5B4A70", margin = margin(b = 12)),
        plot.caption = element_text(colour = "#5B4A70", hjust = 0, size = 11),
        plot.background = element_rect(fill = "white", colour = NA),
        panel.grid.minor = element_blank(),
        legend.position = "top", legend.title = element_blank())

src <- "Source: ClinVar (GRCh38, 2+ star review) P/LP variants matched to gnomAD v4. ACMG SF v3.3 genes (84)."

# Figure 5: top 20 genes, bars by ancestry group
top <- tail(levels(d$Gene), 20)
p5 <- ggplot(subset(d, Gene %in% top), aes(Gene, Per_Person_Burden, fill = Group)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.75) +
  coord_flip() +
  scale_fill_manual(values = cols, breaks = labels) +
  labs(title = "Figure 5: P/LP burden per gene by ancestry (top 20 genes)",
       subtitle = "Burden = 2 \u00d7 sum of allele frequencies of P/LP variants in that gene",
       x = NULL, y = "Expected P/LP alleles per person", caption = src) +
  theme_fig
ggsave("fig5_gene_burden_top20.png", p5, width = 11, height = 10, dpi = 300, bg = "white")

# Figure 6: heatmap of all genes
p6 <- ggplot(d, aes(Group, Gene, fill = Per_Person_Burden)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  scale_fill_gradientn(colours = c("#FBF3DC", "#E3B02F", "#E8833A", "#D6478C", "#7B4FB5"),
                       name = "Burden") +
  scale_x_discrete(position = "top", labels = function(x) sub(" \\(", "\n(", x)) +
  labs(title = "Figure 6: P/LP burden per gene and ancestry group",
       subtitle = "All ACMG genes with P/LP variants; burden = 2 \u00d7 sum of allele frequencies",
       x = NULL, y = NULL, caption = src) +
  theme_fig + theme(axis.text.y = element_text(size = 9), legend.position = "right")
ggsave("fig6_gene_burden_heatmap.png", p6, width = 9, height = 16, dpi = 300, bg = "white")
