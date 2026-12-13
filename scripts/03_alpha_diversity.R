# =============================================================================
# 03_alpha_diversity.R — Alpha diversity by sampling location (19 samples, 4 locations)
# Rarefied to the smallest library (seed 123). Metrics: Observed ASVs, Shannon,
# Gini-Simpson, Pielou's evenness. Tests: Kruskal-Wallis + pairwise Wilcoxon (BH).
# Output: figures/Fig2_alpha_diversity_location.*, tables/alpha_diversity_*.tsv
# =============================================================================
source("scripts/00_helpers.R")
ps <- load_ps()

depth <- min(sample_sums(ps))
ps_r <- rarefy_even_depth(ps, sample.size = depth, rngseed = 123, replace = FALSE, verbose = FALSE)
m <- as(otu_table(ps_r), "matrix"); if (taxa_are_rows(ps_r)) m <- t(m)
sd <- data.frame(sample_data(ps_r), check.names = FALSE)

alpha <- data.frame(sd[, c("Sample", "Location", "Plant_species")],
                    Observed = rowSums(m > 0), Shannon = diversity(m, "shannon"),
                    Simpson = diversity(m, "simpson"))
alpha$Pielou <- alpha$Shannon / log(alpha$Observed)
alpha$Rarefied_depth <- depth
write.table(alpha, file.path(DIR_TAB, "alpha_diversity_per_sample.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

METRICS <- c(Observed = "Observed ASVs", Shannon = "Shannon index",
             Simpson = "Gini-Simpson index", Pielou = "Pielou's evenness")
kw <- do.call(rbind, lapply(names(METRICS), function(k) {
  t <- kruskal.test(alpha[[k]] ~ alpha$Location)
  data.frame(Metric = METRICS[[k]], KW_chi2 = unname(t$statistic), df = unname(t$parameter), p_value = t$p.value)
}))
pw <- do.call(rbind, lapply(names(METRICS), function(k) {
  t <- suppressWarnings(pairwise.wilcox.test(alpha[[k]], alpha$Location, p.adjust.method = "BH", exact = TRUE))
  p <- as.data.frame(as.table(t$p.value)); p <- p[!is.na(p$Freq), ]
  data.frame(Metric = METRICS[[k]], Group1 = p$Var1, Group2 = p$Var2, p_adj_BH = p$Freq)
}))
write.table(kw, file.path(DIR_TAB, "alpha_diversity_kruskal_wallis.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(pw, file.path(DIR_TAB, "alpha_diversity_pairwise_wilcoxon.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

panels <- lapply(names(METRICS), function(k) {
  d <- data.frame(g = alpha$Location, y = alpha[[k]])
  ggplot(d, aes(g, y)) +
    geom_boxplot(aes(colour = g), fill = NA, width = 0.55, linewidth = 0.4, outlier.shape = NA) +
    geom_point(aes(fill = g, shape = g), size = 2.4, stroke = 0.35, colour = "white",
               position = position_jitter(width = 0.08, seed = 1)) +
    scale_colour_manual(values = COL_LOCATION, guide = "none") +
    scale_fill_manual(values = COL_LOCATION, guide = "none") +
    scale_shape_manual(values = SHP_LOCATION, guide = "none") +
    labs(x = NULL, y = METRICS[[k]],
         subtitle = paste0("Kruskal-Wallis p = ", fmt_p(kw$p_value[kw$Metric == METRICS[[k]]]))) +
    theme_pub() + scale_x_discrete(limits = LOCATION_LEVELS, labels = SHORT_LOC2) + theme(axis.text.x = element_text(size = 7),
                        plot.subtitle = element_text(size = 7.5, colour = "grey30"))
})
p <- wrap_plots(panels, nrow = 1) +
  plot_annotation(title = "Alpha diversity of Arctic rhizosphere bacteria by sampling location", tag_levels = "a",
                  caption = paste0("Rarefied to ", format(depth, big.mark = ","), " reads per sample; n = ", n_str(sd), ". ",
                                   "Pairwise Wilcoxon tests (BH-adjusted) in tables/alpha_diversity_pairwise_wilcoxon.tsv."),
                  theme = theme(plot.title = element_text(family = FONT, face = "bold", size = 10),
                                plot.caption = element_text(family = FONT, size = 7, colour = "grey35")))
save_fig(p, "FigS2_alpha_diversity_all_indices", 200, 100)
print(kw); print(pw[pw$p_adj_BH < 0.1, ])

# ---- sensitivity: deeper rarefaction excluding the shallowest libraries -----------------------
ss <- sort(sample_sums(ps))
sens <- do.call(rbind, lapply(c(1, 2, 3), function(k) {          # drop the k-1 smallest libraries
  keep <- names(ss)[k:length(ss)]; dpt <- ss[k]
  pk <- rarefy_even_depth(prune_samples(keep, ps), sample.size = dpt, rngseed = 123, replace = FALSE, verbose = FALSE)
  mk <- as(otu_table(pk), "matrix"); if (taxa_are_rows(pk)) mk <- t(mk)
  sk <- data.frame(sample_data(pk), check.names = FALSE)
  ob <- rowSums(mk > 0); sh <- diversity(mk, "shannon")
  data.frame(Depth = dpt, Samples = length(keep), Excluded = paste(setdiff(names(ss), keep), collapse = ", "),
             KW_p_Observed = kruskal.test(ob ~ sk$Location)$p.value, KW_p_Shannon = kruskal.test(sh ~ sk$Location)$p.value,
             t(sapply(LOCATION_LEVELS, function(l) sprintf("%.0f / %.2f", mean(ob[sk$Location == l]), mean(sh[sk$Location == l])))),
             check.names = FALSE)
}))
write.table(sens, file.path(DIR_TAB, "alpha_diversity_sensitivity_depth.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(sens)
