# =============================================================================
# 05_relative_abundance.R — Taxonomic composition by sampling location (19 samples)
# a/b: phylum level per sample and location mean (top 7 phyla + Others)
# c/d: genus level per sample and location mean (top 6 classified genera + Unclassified + Others)
# e:   heatmap of the 20 most abundant classified genera (log scale)
# Output: figures/Fig4_relative_abundance_location.*, tables/relative_abundance_*.tsv
# =============================================================================
source("scripts/00_helpers.R")
ps <- load_ps()
sd <- data.frame(sample_data(ps), check.names = FALSE)
num <- function(x) as.numeric(sub("\\D+", "", x))
s_ord <- rownames(sd)[order(sd$Location, num(rownames(sd)))]

cnt <- as(otu_table(ps), "matrix"); if (!taxa_are_rows(ps)) cnt <- t(cnt)
rel <- sweep(cnt, 2, colSums(cnt), "/") * 100
tax <- as.data.frame(tax_table(ps), stringsAsFactors = FALSE)
phy <- rowsum(rel, tax$Phylum)
gen <- rowsum(rel, tax$Genus); rownames(gen)[rownames(gen) == "Un_classified"] <- "Unclassified"
gen_cls <- gen[rownames(gen) != "Unclassified", , drop = FALSE]

top_phy <- names(sort(rowMeans(phy), decreasing = TRUE))[1:7]
top_gen <- names(sort(rowMeans(gen_cls), decreasing = TRUE))[1:6]
top20   <- names(sort(rowMeans(gen_cls), decreasing = TRUE))[1:20]

grp_mean <- function(m) sapply(LOCATION_LEVELS, function(l) rowMeans(m[, sd$Location == l, drop = FALSE]))
wtab <- function(m, f) write.table(data.frame(Taxon = rownames(m), round(m, 4), check.names = FALSE),
                                  file.path(DIR_TAB, f), sep = "\t", quote = FALSE, row.names = FALSE)
wtab(phy[order(-rowMeans(phy)), s_ord], "relative_abundance_phylum_per_sample.tsv")
wtab(gen[order(-rowMeans(gen)), s_ord], "relative_abundance_genus_per_sample.tsv")
wtab(grp_mean(phy)[order(-rowMeans(phy)), ], "relative_abundance_phylum_mean_by_location.tsv")
wtab(grp_mean(gen)[order(-rowMeans(gen)), ], "relative_abundance_genus_mean_by_location.tsv")

# Kruskal-Wallis per taxon (top phyla / top 20 genera), BH-adjusted — exploratory
kw_tax <- function(m, taxa, rank) {
  r <- do.call(rbind, lapply(taxa, function(t) data.frame(Rank = rank, Taxon = t,
       p_value = kruskal.test(m[t, rownames(sd)] ~ sd$Location)$p.value)))
  r$p_adj_BH <- p.adjust(r$p_value, "BH"); r
}
write.table(rbind(kw_tax(phy, top_phy, "Phylum"), kw_tax(gen_cls, top20, "Genus")),
            file.path(DIR_TAB, "relative_abundance_kruskal_wallis.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

fill_vals <- function(keep) {
  v <- setNames(PAL8[seq_along(keep)], keep)
  if ("Unclassified" %in% keep) v["Unclassified"] <- "#8d8c85"
  c(v, Others = GREY_OTHER)
}
long <- function(m, keep) {
  m2 <- rbind(m[keep, , drop = FALSE], Others = colSums(m[!rownames(m) %in% keep, , drop = FALSE]))
  data.frame(Taxon = factor(rep(rownames(m2), ncol(m2)), levels = rev(c(keep, "Others"))),
             X = rep(colnames(m2), each = nrow(m2)), Abund = as.vector(m2))
}
bar <- function(m, keep, legend_title, italic, per_sample) {
  if (!per_sample) m <- grp_mean(m)                       # location means
  d <- long(m, keep)
  if (per_sample) {
    d$X <- factor(d$X, levels = s_ord); d$Group <- sd[as.character(d$X), "Location"]
  } else d$X <- factor(d$X, levels = LOCATION_LEVELS)
  p <- ggplot(d, aes(X, Abund, fill = Taxon)) +
    geom_col(width = 0.82, colour = "white", linewidth = 0.25) +
    scale_y_continuous(expand = c(0, 0)) + coord_cartesian(ylim = c(0, 100)) +
    scale_fill_manual(values = fill_vals(keep), breaks = c(keep, "Others"),
                      labels = if (italic) italic_labeller else waiver(), name = legend_title) +
    labs(x = NULL, y = if (per_sample) "Relative abundance (%)" else "Mean relative abundance (%)") +
    theme_pub() + theme(strip.text = element_text(size = 7))
  if (per_sample) p + facet_grid(~ Group, scales = "free_x", space = "free_x",
                                 labeller = labeller(Group = SHORT_LOC2)) +
    theme(panel.spacing.x = unit(1.5, "mm"), axis.text.x = element_text(angle = 90, vjust = 0.5, size = 6.5))
  else p + scale_x_discrete(labels = SHORT_LOC) + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 7))
}

a <- bar(phy, top_phy, "Phylum", FALSE, TRUE);  b <- bar(phy, top_phy, "Phylum", FALSE, FALSE)
c <- bar(gen, c(top_gen, "Unclassified"), "Genus", TRUE, TRUE)
d <- bar(gen, c(top_gen, "Unclassified"), "Genus", TRUE, FALSE)

hm <- gen_cls[top20, s_ord]
hd <- data.frame(Taxon = factor(rep(rownames(hm), ncol(hm)), levels = rev(top20)),
                 Sample = factor(rep(colnames(hm), each = nrow(hm)), levels = s_ord),
                 Abund = as.vector(hm))
hd$Group <- sd[as.character(hd$Sample), "Location"]
e <- ggplot(hd, aes(Sample, Taxon, fill = log10(Abund + 0.01))) +
  geom_tile(colour = "white", linewidth = 0.4) +
  facet_grid(~ Group, scales = "free_x", space = "free_x", labeller = labeller(Group = SHORT_LOC)) +
  scale_fill_gradientn(colours = c("#f3f2ee", "#cde2fb", "#86b6ef", "#3987e5", "#1c5cab", "#0d366b"),
                       name = "Relative\nabundance (%)", breaks = log10(c(0, 0.1, 1, 10) + 0.01),
                       labels = c("0", "0.1", "1", "10")) +
  scale_y_discrete(labels = italic_labeller) + labs(x = NULL, y = NULL) +
  theme_pub() + theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text.x = element_text(angle = 90, vjust = 0.5, size = 6.5),
                      strip.text = element_text(size = 7), panel.spacing.x = unit(1.5, "mm"))

p <- ((a | b) + plot_layout(widths = c(3, 1), guides = "collect")) /
     ((c | d) + plot_layout(widths = c(3, 1), guides = "collect")) /
     e + plot_layout(heights = c(1, 1, 1.5)) +
  plot_annotation(title = "Bacterial composition of Arctic rhizosphere by sampling location", tag_levels = "a",
                  caption = paste0("n = ", nrow(sd), " (", n_str(sd), "). Unclassified = ASVs without genus assignment. e: 20 most abundant classified genera."),
                  theme = theme(plot.title = element_text(family = FONT, face = "bold", size = 10),
                                plot.caption = element_text(family = FONT, size = 7, colour = "grey35")))
save_fig(p, "FigS5_relative_abundance_per_sample", 190, 250)
print(round(grp_mean(phy)[top_phy, ], 1))
