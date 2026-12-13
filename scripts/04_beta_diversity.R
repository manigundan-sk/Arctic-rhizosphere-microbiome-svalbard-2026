# =============================================================================
# 04_beta_diversity.R — Beta diversity by sampling location (19 samples, 4 locations)
# PCoA: Bray-Curtis (relative abundance) and Jaccard (presence/absence after rarefaction).
# Tests: PERMANOVA (adonis2, 9,999 perm.), pairwise PERMANOVA (BH), beta-dispersion.
# Output: figures/Fig3_beta_diversity_location.*, tables/beta_diversity_*.tsv
# =============================================================================
source("scripts/00_helpers.R")
ps <- load_ps()
set.seed(123)

sd <- data.frame(sample_data(ps), check.names = FALSE)
mat <- function(p) { m <- as(otu_table(p), "matrix"); if (taxa_are_rows(p)) t(m) else m }
ps_rel <- transform_sample_counts(ps, function(x) x / sum(x))
ps_rar <- rarefy_even_depth(ps, sample.size = min(sample_sums(ps)), rngseed = 123, verbose = FALSE)
DIST <- list(`Bray-Curtis` = vegdist(mat(ps_rel), "bray"),
             Jaccard       = vegdist(mat(ps_rar), "jaccard", binary = TRUE))

glob <- do.call(rbind, lapply(names(DIST), function(dn) {
  a <- adonis2(DIST[[dn]] ~ Location, data = sd, permutations = 9999)
  b <- permutest(betadisper(DIST[[dn]], sd$Location), permutations = 9999)
  data.frame(Distance = dn, PERMANOVA_F = a$F[1], R2 = a$R2[1], p_value = a$`Pr(>F)`[1],
             Dispersion_F = b$tab$F[1], Dispersion_p = b$tab$`Pr(>F)`[1])
}))
pairs <- do.call(rbind, lapply(names(DIST), function(dn) {
  cmb <- combn(LOCATION_LEVELS, 2)
  r <- do.call(rbind, lapply(seq_len(ncol(cmb)), function(i) {
    keep <- sd$Location %in% cmb[, i]
    d <- as.dist(as.matrix(DIST[[dn]])[keep, keep])
    a <- adonis2(d ~ Location, data = droplevels(sd[keep, ]), permutations = 9999)
    data.frame(Distance = dn, Group1 = cmb[1, i], Group2 = cmb[2, i],
               F = a$F[1], R2 = a$R2[1], p_value = a$`Pr(>F)`[1])
  }))
  r$p_adj_BH <- p.adjust(r$p_value, "BH"); r
}))
write.table(glob,  file.path(DIR_TAB, "beta_diversity_permanova.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(pairs, file.path(DIR_TAB, "beta_diversity_pairwise_permanova.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

pcoa_panel <- function(dn) {
  pc <- cmdscale(DIST[[dn]], k = 2, eig = TRUE)
  pct <- round(100 * pc$eig[1:2] / sum(pc$eig[pc$eig > 0]), 1)
  d <- data.frame(PC1 = pc$points[, 1], PC2 = pc$points[, 2], g = sd$Location, s = rownames(sd))
  hull <- do.call(rbind, lapply(split(d, d$g), function(x) x[chull(x$PC1, x$PC2), ]))
  st <- glob[glob$Distance == dn, ]
  ggplot(d, aes(PC1, PC2)) +
    geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey88") +
    geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey88") +
    geom_polygon(data = hull, aes(fill = g, colour = g), alpha = 0.12, linewidth = 0.35,
                 linetype = "dashed", show.legend = FALSE) +
    geom_point(aes(fill = g, shape = g), size = 3, stroke = 0.4, colour = "white") +
    geom_text_repel(aes(label = s), size = 2.4, family = FONT, colour = "grey30",
                    min.segment.length = 0.3, seed = 1, box.padding = 0.3) +
    scale_fill_manual(values = COL_LOCATION, name = NULL) +
    scale_colour_manual(values = COL_LOCATION, guide = "none") +
    scale_shape_manual(values = SHP_LOCATION, name = NULL) +
    labs(title = paste0("PCoA – ", dn),
         subtitle = sprintf("PERMANOVA R² = %.2f, %s\nBeta-dispersion %s",
                            st$R2, p_eq(st$p_value), p_eq(st$Dispersion_p)),
         x = paste0("PCoA1 (", pct[1], "%)"), y = paste0("PCoA2 (", pct[2], "%)")) +
    theme_pub() + theme(aspect.ratio = 1, plot.subtitle = element_text(size = 7.5, colour = "grey30"))
}

p <- (pcoa_panel("Bray-Curtis") + pcoa_panel("Jaccard")) +
  plot_layout(guides = "collect") +
  plot_annotation(title = "Beta diversity of Arctic rhizosphere bacteria by sampling location", tag_levels = "a",
                  caption = paste0("n = ", nrow(sd), " (", n_str(sd), "). Bray-Curtis on relative abundance; Jaccard on presence/absence after rarefaction; 9,999 permutations.\nDashed outlines = convex hull of each location. Pairwise PERMANOVA in tables/beta_diversity_pairwise_permanova.tsv."),
                  theme = theme(plot.title = element_text(family = FONT, face = "bold", size = 10),
                                plot.caption = element_text(family = FONT, size = 6.5, colour = "grey35"))) &
  theme(legend.position = "bottom")
save_fig(p, "FigS3_beta_diversity_BrayCurtis_Jaccard", 190, 120)
print(glob); print(pairs)
