# =============================================================================
# 08_phylogeny.R — Maximum-likelihood phylogeny of ASVs (MAFFT + FastTree, GTR + Gamma)
#  * all ASVs -> midpoint-rooted tree used for UniFrac beta diversity
#  * core ASVs of the three locations -> annotated tree (core membership + abundance)
# Requires the command-line tools `mafft` (v7.505) and `fasttree` (FastTree 2.1.11).
# Output: data/ASV_tree.nwk, figures/Fig7_core_phylogeny.*, figures/FigS1_unifrac_pcoa.*,
#         tables/unifrac_permanova.tsv, tables/core_tree_tips.tsv
# =============================================================================
source("scripts/00_helpers.R")
suppressPackageStartupMessages({ library(ape); library(phangorn); library(Biostrings) })
ps <- load_ps()
sd <- data.frame(sample_data(ps), check.names = FALSE)
set.seed(123)
dir.create(file.path(DIR_DATA, "phylogeny"), showWarnings = FALSE)
run_tree <- function(fa, prefix) {
  aln <- file.path(DIR_DATA, "phylogeny", paste0(prefix, "_mafft.fasta"))
  nwk <- file.path(DIR_DATA, "phylogeny", paste0(prefix, "_fasttree.nwk"))
  system2("mafft", c("--auto", "--thread", "2", "--quiet", fa), stdout = aln)
  system2("fasttree", c("-nt", "-gtr", "-gamma", "-quiet", aln), stdout = nwk)
  midpoint(read.tree(nwk))
}

# ---- 1. full ASV tree + UniFrac ------------------------------------------------------------
fa_all <- file.path(DIR_DATA, "phylogeny", "all_ASVs.fasta")
writeXStringSet(refseq(ps), fa_all)
tr <- run_tree(fa_all, "all_ASVs")
write.tree(tr, file.path(DIR_DATA, "ASV_tree.nwk"))
ps_t <- merge_phyloseq(ps, phy_tree(tr))
ps_rel <- transform_sample_counts(ps_t, function(x) x / sum(x))
ps_rar <- rarefy_even_depth(ps_t, sample.size = min(sample_sums(ps_t)), rngseed = 123, verbose = FALSE)
UF <- list(`Weighted UniFrac` = UniFrac(ps_rel, weighted = TRUE), `Unweighted UniFrac` = UniFrac(ps_rar, weighted = FALSE))
uf_stats <- do.call(rbind, lapply(names(UF), function(n) {
  a <- adonis2(UF[[n]] ~ Location, data = sd, permutations = 9999)
  b <- permutest(betadisper(UF[[n]], sd$Location), permutations = 9999)
  data.frame(Distance = n, F = a$F[1], R2 = a$R2[1], p_value = a$`Pr(>F)`[1], Dispersion_p = b$tab$`Pr(>F)`[1])
}))
write.table(uf_stats, file.path(DIR_TAB, "unifrac_permanova.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(uf_stats)

uf_panel <- function(n) {
  pc <- cmdscale(UF[[n]], k = 2, eig = TRUE); pct <- round(100 * pc$eig[1:2] / sum(pc$eig[pc$eig > 0]), 1)
  d <- data.frame(PC1 = pc$points[, 1], PC2 = pc$points[, 2], g = sd$Location, s = rownames(sd))
  hull <- do.call(rbind, lapply(split(d, d$g), function(x) x[chull(x$PC1, x$PC2), ]))
  st <- uf_stats[uf_stats$Distance == n, ]
  ggplot(d, aes(PC1, PC2)) +
    geom_polygon(data = hull, aes(fill = g, colour = g), alpha = 0.12, linewidth = 0.35, linetype = "dashed", show.legend = FALSE) +
    geom_point(aes(fill = g, shape = g), size = 3, colour = "white", stroke = 0.4) +
    geom_text_repel(aes(label = s), size = 2.4, family = FONT, colour = "grey30", seed = 1) +
    scale_fill_manual(values = COL_LOCATION, name = NULL) + scale_colour_manual(values = COL_LOCATION, guide = "none") +
    scale_shape_manual(values = SHP_LOCATION, name = NULL) +
    labs(title = paste0("PCoA – ", n), subtitle = sprintf("PERMANOVA R² = %.2f, %s; dispersion %s", st$R2, p_eq(st$p_value), p_eq(st$Dispersion_p)),
         x = paste0("PCoA1 (", pct[1], "%)"), y = paste0("PCoA2 (", pct[2], "%)")) +
    theme_pub() + theme(aspect.ratio = 1, plot.subtitle = element_text(size = 7, colour = "grey30"))
}
pS <- (uf_panel("Weighted UniFrac") + uf_panel("Unweighted UniFrac")) + plot_layout(guides = "collect") +
  plot_annotation(title = "Phylogenetic beta diversity (UniFrac) by sampling location", tag_levels = "a",
                  caption = paste0("Tree: MAFFT alignment of ", ntaxa(ps), " ASVs, FastTree GTR + Gamma, midpoint-rooted. Weighted on relative abundance; unweighted after rarefaction."),
                  theme = theme(plot.title = element_text(family = FONT, face = "bold", size = 10),
                                plot.caption = element_text(family = FONT, size = 6.5, colour = "grey35"))) &
  theme(legend.position = "bottom")
save_fig(pS, "FigS4_UniFrac_PCoA", 190, 120)

# ---- 2. Core ASV tree -------------------------------------------------------------------------
cs <- readRDS(file.path(DIR_DATA, "core_sets.rds"))
core_ids <- sort(unique(unlist(cs$sets)))
fa_core <- file.path(DIR_DATA, "phylogeny", "core_ASVs.fasta")
writeXStringSet(refseq(ps)[core_ids], fa_core)
ct <- ladderize(run_tree(fa_core, "core_ASVs"))
write.tree(ct, file.path(DIR_DATA, "phylogeny", "core_ASVs_rooted.nwk"))

tax <- as.data.frame(tax_table(ps), stringsAsFactors = FALSE)
cnt <- as(otu_table(ps), "matrix"); if (!taxa_are_rows(ps)) cnt <- t(cnt)
rel <- sweep(cnt, 2, colSums(cnt), "/") * 100
meanab <- sapply(LOCATION_LEVELS, function(l) rowMeans(rel[, sd$Location == l, drop = FALSE]))

# layout from ape (no plotting), drawn in ggplot so the style matches the other figures
pdf(NULL); plot.phylo(ct, plot = FALSE); lp <- get("last_plot.phylo", envir = .PlotPhyloEnv); dev.off()
xx <- lp$xx; yy <- lp$yy; ntip <- Ntip(ct)
e <- ct$edge
seg_h <- data.frame(x = xx[e[, 1]], xend = xx[e[, 2]], y = yy[e[, 2]], yend = yy[e[, 2]])
seg_v <- do.call(rbind, lapply(unique(e[, 1]), function(n) { ch <- e[e[, 1] == n, 2]; data.frame(x = xx[n], xend = xx[n], y = min(yy[ch]), yend = max(yy[ch])) }))
tips <- data.frame(ASV = ct$tip.label, y = yy[1:ntip], x = xx[1:ntip])
tips$Phylum <- tax[tips$ASV, "Phylum"]; tips$Genus <- genus_label(tax[tips$ASV, ])
top_phy <- names(sort(table(tips$Phylum), decreasing = TRUE))[1:7]
tips$PhylumG <- factor(ifelse(tips$Phylum %in% top_phy, tips$Phylum, "Others"), levels = c(top_phy, "Others"))
xmax <- max(xx)
# annotation columns: core membership (filled square) + mean abundance (square size)
ann <- do.call(rbind, lapply(seq_along(LOCATION_LEVELS), function(i) {
  l <- LOCATION_LEVELS[i]
  data.frame(ASV = tips$ASV, y = tips$y, Location = l, x = xmax * (1.42 + 0.07 * i),
             core = tips$ASV %in% cs$sets[[l]], ab = meanab[tips$ASV, l])
}))
ann$Location <- factor(ann$Location, levels = LOCATION_LEVELS)
write.table(data.frame(ASV_ID = rev(tips$ASV[order(tips$y)]), Phylum = rev(tips$Phylum[order(tips$y)]), Genus = rev(tips$Genus[order(tips$y)]),
                       sapply(LOCATION_LEVELS, function(l) rev(tips$ASV[order(tips$y)]) %in% cs$sets[[l]]), check.names = FALSE),
            file.path(DIR_TAB, "core_tree_tips.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
phy_cols <- c(setNames(PAL8[1:7], top_phy), Others = GREY_OTHER)
hdr <- data.frame(x = xmax * (1.42 + 0.07 * seq_along(LOCATION_LEVELS)), y = ntip + 2,
                  lab = unname(SHORT_LOC))
p <- ggplot() +
  geom_segment(data = seg_h, aes(x, y, xend = xend, yend = yend), linewidth = 0.25, colour = "grey35") +
  geom_segment(data = seg_v, aes(x, y, xend = xend, yend = yend), linewidth = 0.25, colour = "grey35") +
  geom_point(data = tips, aes(x, y, fill = PhylumG), shape = 21, size = 1.3, stroke = 0.15, colour = "white") +
  geom_text(data = tips, aes(xmax * 1.02, y, label = paste0(ASV, "  ", Genus)), hjust = 0, size = 1.55, family = FONT, colour = "grey20") +
  geom_point(data = ann[ann$core, ], aes(x, y, colour = Location, size = ab), shape = 15) +
  geom_point(data = ann[!ann$core, ], aes(x, y), shape = 0, size = 0.9, colour = "grey85", stroke = 0.2) +
  geom_text(data = hdr, aes(x, y, label = lab), angle = 50, hjust = 0, size = 2.2, family = FONT, colour = "grey20") +
  scale_fill_manual(values = phy_cols, name = "Phylum") +
  scale_colour_manual(values = COL_LOCATION, name = "Core in") +
  scale_size_continuous(range = c(0.6, 2.4), name = "Mean rel.\nabundance (%)", breaks = c(0.1, 0.5, 1, 2)) +
  scale_y_continuous(expand = expansion(add = c(1, 8))) +
  coord_cartesian(clip = "off") +
  labs(title = "Maximum-likelihood phylogeny of the core rhizosphere ASVs",
       subtitle = sprintf("%d core ASVs (MAFFT + FastTree, GTR + Gamma, midpoint-rooted); squares = core membership, size = mean relative abundance", ntip),
       caption = "Core ASV = detected (>= 0.01%) in >= 75% of the samples of a location.") +
  theme_void(base_family = FONT) +
  theme(plot.title = element_text(face = "bold", size = 10), plot.subtitle = element_text(size = 7, colour = "grey30"),
        plot.caption = element_text(size = 6.5, colour = "grey35"), legend.position = "right",
        legend.text = element_text(size = 7), legend.title = element_text(size = 7.5),
        plot.margin = margin(5, 5, 5, 5))
save_fig(p, "FigS6_core_ASV_phylogeny", 190, max(180, 1.25 * ntip + 30))
