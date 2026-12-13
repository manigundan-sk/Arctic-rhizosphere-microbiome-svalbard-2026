# =============================================================================
# 13_Fig2_diversity_composition.R — Fig. 2: diversity and composition by location
#  a observed ASVs · b Shannon index · c PCoA (Bray-Curtis) · d top 10 phyla · e top 10 genera
# Requires outputs of 03 (alpha tables) and 05 (relative abundance tables).
# =============================================================================
source("scripts/00_helpers.R")
ps <- load_ps()
sd <- data.frame(sample_data(ps), check.names = FALSE)
set.seed(123)
SHORTLAB <- SHORT_LOC2
SHORT1 <- SHORT_LOC2

alpha <- read.delim(file.path(DIR_TAB, "alpha_diversity_per_sample.tsv"))
alpha$Location <- factor(alpha$Location, levels = LOCATION_LEVELS)
kw <- read.delim(file.path(DIR_TAB, "alpha_diversity_kruskal_wallis.tsv"))
abox <- function(v, ylab, metric) {
  ggplot(alpha, aes(Location, .data[[v]])) +
    geom_boxplot(aes(colour = Location), fill = NA, width = 0.55, linewidth = 0.4, outlier.shape = NA) +
    geom_point(aes(fill = Location, shape = Location), size = 2.2, colour = "white", stroke = 0.35,
               position = position_jitter(width = 0.08, seed = 1)) +
    annotate("text", x = 2.5, y = Inf, vjust = 1.3, size = 2.3, family = FONT, colour = "grey30",
             label = paste0("Kruskal-Wallis P = ", sub("^0", "0", fmt_p(kw$p_value[kw$Metric == metric])))) +
    scale_colour_manual(values = COL_LOCATION, guide = "none") + scale_fill_manual(values = COL_LOCATION, guide = "none") +
    scale_shape_manual(values = SHP_LOCATION, guide = "none") + scale_x_discrete(labels = SHORT1) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
    labs(x = NULL, y = ylab) + theme_pub(7.5) + theme(axis.text.x = element_text(size = 6.3))
}
pa <- abox("Observed", "Observed ASVs", "Observed ASVs")
pb <- abox("Shannon", "Shannon index", "Shannon index")

# c: PCoA Bray-Curtis
m <- as(otu_table(transform_sample_counts(ps, function(x) x / sum(x))), "matrix"); if (taxa_are_rows(ps)) m <- t(m)
bc <- vegdist(m, "bray"); pc <- cmdscale(bc, k = 2, eig = TRUE); pct <- round(100 * pc$eig[1:2] / sum(pc$eig[pc$eig > 0]), 1)
st <- read.delim(file.path(DIR_TAB, "beta_diversity_permanova.tsv")); st <- st[st$Distance == "Bray-Curtis", ]
d <- data.frame(PC1 = pc$points[, 1], PC2 = pc$points[, 2], g = sd$Location, s = rownames(sd))
hull <- do.call(rbind, lapply(split(d, d$g), function(x) x[chull(x$PC1, x$PC2), ]))
pcp <- ggplot(d, aes(PC1, PC2)) +
  geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey88") + geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey88") +
  geom_polygon(data = hull, aes(fill = g, colour = g), alpha = 0.12, linewidth = 0.35, linetype = "dashed", show.legend = FALSE) +
  geom_point(aes(fill = g, shape = g), size = 2.6, colour = "white", stroke = 0.4) +
  geom_text_repel(aes(label = s), size = 2.1, family = FONT, colour = "grey30", seed = 1, box.padding = 0.25, min.segment.length = 0.3) +
  annotate("text", x = -Inf, y = Inf, hjust = -0.05, vjust = 1.2, size = 2.2, family = FONT, colour = "grey25",
           label = sprintf("PERMANOVA\nR² = %.2f, P %s", st$R2, ifelse(st$p_value < 0.001, "< 0.001", paste("=", fmt_p(st$p_value)))), lineheight = 0.9) +
  scale_fill_manual(values = COL_LOCATION, name = NULL) + scale_colour_manual(values = COL_LOCATION, guide = "none") +
  scale_shape_manual(values = SHP_LOCATION, name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0.08, 0.18))) +
  labs(x = paste0("PCoA1 (", pct[1], "%)"), y = paste0("PCoA2 (", pct[2], "%)")) +
  theme_pub(7.5) + theme(legend.position = "bottom", legend.text = element_text(size = 6.5)) +
  guides(fill = guide_legend(nrow = 2), shape = guide_legend(nrow = 2))

# d/e: top 10 phyla and genera, location means
TAXPAL <- c("#3b6ea8", "#e07b39", "#4f9d69", "#c8473f", "#8a6bb1", "#d6a32e", "#4bb3c4", "#a0522d", "#d47fb3", "#6b8e23")
mean_bar <- function(file, legend_title, italic, show_others = TRUE) {
  t <- read.delim(file.path(DIR_TAB, file), check.names = FALSE)
  rownames(t) <- t$Taxon; t <- as.matrix(t[, LOCATION_LEVELS])
  rows <- rownames(t)[rownames(t) != "Unclassified"]
  top <- rows[order(-rowMeans(t[rows, , drop = FALSE]))][1:10]
  keep <- top                                                   # top 10 taxa only; the rest (incl. unclassified) = Others
  oth <- colSums(t[!rownames(t) %in% keep, , drop = FALSE])
  m2 <- if (show_others) rbind(t[keep, , drop = FALSE], Others = oth) else t[keep, , drop = FALSE]
  dd <- data.frame(Taxon = rep(rownames(m2), ncol(m2)), Location = rep(colnames(m2), each = nrow(m2)), Pct = as.vector(m2))
  dd$Taxon <- factor(dd$Taxon, levels = rev(rownames(m2))); dd$Location <- factor(dd$Location, levels = LOCATION_LEVELS)
  cols <- c(setNames(TAXPAL, top), Others = "#cfcdc6")
  ggplot(dd, aes(Location, Pct, fill = Taxon)) +
    geom_col(width = 0.72, colour = "white", linewidth = 0.25) +
    scale_fill_manual(values = cols, breaks = rownames(m2), labels = function(x) { if (italic) italic_labeller(sub("^Others$", "Others", x)) else x }, name = legend_title) +
    scale_x_discrete(labels = SHORTLAB) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.04))) +
    coord_cartesian(ylim = c(0, if (show_others) 100 else max(colSums(m2)) * 1.05)) +
    labs(x = NULL, y = if (show_others) "Mean relative abundance (%)" else "Mean relative abundance of top 10 genera (%)") +
    theme_pub(7.5) + theme(axis.text.x = element_text(size = 6.3), legend.text = element_text(size = 6.3),
                           legend.title = element_text(size = 7, face = "bold"), legend.key.size = unit(2.8, "mm"))
}
pd <- mean_bar("relative_abundance_phylum_mean_by_location.tsv", "Phylum", FALSE)
pe <- mean_bar("relative_abundance_genus_mean_by_location.tsv", "Genus", TRUE, show_others = FALSE)

p <- (pa | pb | pcp) / (pd | pe) + plot_layout(heights = c(1, 1.15)) +
  plot_annotation(tag_levels = "a") & theme(plot.tag = element_text(family = FONT, face = "bold", size = 10))
save_fig(p, "Fig2_diversity_and_composition", 183, 175)
