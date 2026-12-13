# =============================================================================
# 09_picrust2_siderophore.R — PICRUSt2-predicted siderophore genes by sampling location
# PICRUSt2 v2.6.3 was run outside R (commands in README / methods; outputs in data/picrust2):
#   place_seqs.py (EPA-ng, pruned 5,690-genome reference) -> hsp.py (mp; 16S + NSTI, KO, EC)
#   -> metagenome_pipeline.py (--strat_out, max NSTI 2) -> pathway_pipeline.py (MetaCyc, -db oldIMG)
# Output: tables/picrust2_*.tsv, figures/Fig8_picrust2_siderophore.*
# =============================================================================
source("scripts/00_helpers.R")
ps <- load_ps()
sd <- data.frame(sample_data(ps), check.names = FALSE)
P <- file.path(DIR_DATA, "picrust2")
rdz <- function(f) read.delim(gzfile(file.path(P, f)), check.names = FALSE)

ko <- rdz("KO_pred_metagenome_unstrat.tsv.gz"); rownames(ko) <- ko[[1]]; ko <- as.matrix(ko[, rownames(sd)])
cpm <- sweep(ko, 2, colSums(ko), "/") * 1e6                     # copies per million predicted genes

# ---- siderophore KO catalogue (KEGG orthology; descriptions from PICRUSt2 ko_info) ----------
cat_tab <- read.delim(text = "KO\tGene\tCategory\tRole
K02361\tentC\tCatecholate (enterobactin/bacillibactin)\tBiosynthesis
K01252\tentB/dhbB\tCatecholate (enterobactin/bacillibactin)\tBiosynthesis
K00216\tentA\tCatecholate (enterobactin/bacillibactin)\tBiosynthesis
K02363\tentE/dhbE\tCatecholate (enterobactin/bacillibactin)\tBiosynthesis
K02364\tentF\tCatecholate (enterobactin/bacillibactin)\tBiosynthesis
K02362\tentD\tCatecholate (enterobactin/bacillibactin)\tBiosynthesis
K04780\tdhbF\tCatecholate (enterobactin/bacillibactin)\tBiosynthesis
K08225\tentS\tCatecholate (enterobactin/bacillibactin)\tExport
K04781\tmbtI/ybtS\tSalicylate-capped (mycobactin/yersiniabactin/pyochelin)\tBiosynthesis
K01851\tpchA\tSalicylate-capped (mycobactin/yersiniabactin/pyochelin)\tBiosynthesis
K04782\tpchB\tSalicylate-capped (mycobactin/yersiniabactin/pyochelin)\tBiosynthesis
K04783\tybtE\tSalicylate-capped (mycobactin/yersiniabactin/pyochelin)\tBiosynthesis
K04784\tirp2\tSalicylate-capped (mycobactin/yersiniabactin/pyochelin)\tBiosynthesis
K04785\tirp3\tSalicylate-capped (mycobactin/yersiniabactin/pyochelin)\tBiosynthesis
K04786\tirp1\tSalicylate-capped (mycobactin/yersiniabactin/pyochelin)\tBiosynthesis
K05374\tirp4\tSalicylate-capped (mycobactin/yersiniabactin/pyochelin)\tBiosynthesis
K04787\tmbtA\tSalicylate-capped (mycobactin/yersiniabactin/pyochelin)\tBiosynthesis
K04788\tmbtB\tSalicylate-capped (mycobactin/yersiniabactin/pyochelin)\tBiosynthesis
K04789\tmbtE\tSalicylate-capped (mycobactin/yersiniabactin/pyochelin)\tBiosynthesis
K04790\tmbtC\tSalicylate-capped (mycobactin/yersiniabactin/pyochelin)\tBiosynthesis
K04791\tmbtD\tSalicylate-capped (mycobactin/yersiniabactin/pyochelin)\tBiosynthesis
K04792\tmbtF\tSalicylate-capped (mycobactin/yersiniabactin/pyochelin)\tBiosynthesis
K04793\tmbtG\tSalicylate-capped (mycobactin/yersiniabactin/pyochelin)\tBiosynthesis
K12238\tpchD\tSalicylate-capped (mycobactin/yersiniabactin/pyochelin)\tBiosynthesis
K12240\tpchF\tSalicylate-capped (mycobactin/yersiniabactin/pyochelin)\tBiosynthesis
K12241\tpchG\tSalicylate-capped (mycobactin/yersiniabactin/pyochelin)\tBiosynthesis
K12242\tpchC\tSalicylate-capped (mycobactin/yersiniabactin/pyochelin)\tBiosynthesis
K03894\tiucA\tHydroxamate / NIS (aerobactin-type)\tBiosynthesis
K03895\tiucC\tHydroxamate / NIS (aerobactin-type)\tBiosynthesis
K03896\tiucB\tHydroxamate / NIS (aerobactin-type)\tBiosynthesis
K03897\tiucD\tHydroxamate / NIS (aerobactin-type)\tBiosynthesis
K13745\tddc\tHydroxamate / NIS (aerobactin-type)\tBiosynthesis
K10531\tpvdA\tPyoverdine\tBiosynthesis
K07116\tpvdQ\tPyoverdine\tBiosynthesis
K06160\tpvdE\tPyoverdine\tExport
K04778\tvibH\tCatecholate (enterobactin/bacillibactin)\tBiosynthesis
K02014\tTC.FEV.OM\tTonB-dependent receptors\tUptake
K16088\tfhuE/fpvA\tTonB-dependent receptors\tUptake
K16089\tcirA\tTonB-dependent receptors\tUptake
K16090\tfiu\tTonB-dependent receptors\tUptake
K16091\tfecA\tTonB-dependent receptors\tUptake
K19611\tfepA\tTonB-dependent receptors\tUptake
K03832\ttonB\tTonB-ExbB-ExbD energy transduction\tUptake
K03561\texbB\tTonB-ExbB-ExbD energy transduction\tUptake
K03559\texbD\tTonB-ExbB-ExbD energy transduction\tUptake
K02013\tABC.FEV.A\tFe-siderophore ABC transporter\tUptake
K02015\tABC.FEV.P\tFe-siderophore ABC transporter\tUptake
K02016\tABC.FEV.S\tFe-siderophore ABC transporter\tUptake
K13255\tfhuF\tFe release (reductase/esterase)\tUptake
K07229\tyqjH\tFe release (reductase/esterase)\tUptake
K07214\tfes\tFe release (reductase/esterase)\tUptake
K03711\tfur\tRegulation (Fur)\tRegulation", stringsAsFactors = FALSE)
cat_tab$Present <- cat_tab$KO %in% rownames(cpm)
CATS <- unique(cat_tab$Category)

# ---- per-KO table and tests -------------------------------------------------------------------
pres <- cat_tab[cat_tab$Present, ]
kt <- cbind(pres, round(cpm[pres$KO, , drop = FALSE], 3))
kt$KW_p <- apply(cpm[pres$KO, , drop = FALSE], 1, function(v) if (sd(v) > 0) kruskal.test(v ~ sd$Location)$p.value else NA)
kt$KW_p_BH <- p.adjust(kt$KW_p, "BH")
for (l in LOCATION_LEVELS) kt[[paste0("Mean_CPM_", l)]] <- rowMeans(cpm[pres$KO, sd$Location == l, drop = FALSE])
write.table(kt, file.path(DIR_TAB, "picrust2_siderophore_KOs.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(cat_tab[!cat_tab$Present, c("KO", "Gene", "Category")], file.path(DIR_TAB, "picrust2_siderophore_KOs_not_predicted.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# category sums per sample
csum <- t(sapply(CATS, function(cg) colSums(cpm[intersect(pres$KO[pres$Category == cg], rownames(cpm)), , drop = FALSE])))
bios <- colSums(cpm[pres$KO[pres$Role == "Biosynthesis"], , drop = FALSE])
upt  <- colSums(cpm[pres$KO[pres$Role == "Uptake"], , drop = FALSE])
csum <- rbind(csum, `All biosynthesis genes` = bios, `All uptake genes` = upt)
ctest <- do.call(rbind, lapply(rownames(csum), function(cg) {
  v <- csum[cg, ]
  kw <- kruskal.test(v ~ sd$Location)
  pw <- suppressWarnings(pairwise.wilcox.test(v, sd$Location, p.adjust.method = "BH", exact = TRUE)$p.value)
  data.frame(Category = cg, t(sapply(LOCATION_LEVELS, function(l) round(mean(v[sd$Location == l]), 2))),
             KW_chi2 = unname(kw$statistic), KW_p = kw$p.value,
             setNames(as.list(sapply(combn(LOCATION_LEVELS, 2, simplify = FALSE), function(x) pw[x[2], x[1]])),
                      sapply(combn(unname(SHORT_LOC), 2, simplify = FALSE), function(x) paste0("p_BH_", x[1], "_vs_", x[2]))),
             check.names = FALSE)
}))
ctest$KW_p_BH <- p.adjust(ctest$KW_p, "BH")
write.table(ctest, file.path(DIR_TAB, "picrust2_siderophore_categories.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(data.frame(Category = rownames(csum), round(csum, 3), check.names = FALSE),
            file.path(DIR_TAB, "picrust2_siderophore_categories_per_sample.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(ctest[, c(1:5, 7)])

# functional beta diversity (all KOs)
fb <- vegan::adonis2(vegan::vegdist(t(cpm), "bray") ~ Location, data = sd, permutations = 9999)
nsti <- rdz("weighted_nsti.tsv.gz")
write.table(data.frame(Test = "PERMANOVA Bray-Curtis on all predicted KOs (CPM)", R2 = fb$R2[1], F = fb$F[1], p = fb$`Pr(>F)`[1],
                       KOs = nrow(cpm), Weighted_NSTI_range = paste(round(range(nsti$weighted_NSTI), 3), collapse = "-")),
            file.path(DIR_TAB, "picrust2_functional_permanova.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("Functional PERMANOVA R2 = %.2f p = %.4f; weighted NSTI %s\n", fb$R2[1], fb$`Pr(>F)`[1], paste(round(range(nsti$weighted_NSTI), 3), collapse = "-")))

# MetaCyc siderophore pathways
pw <- rdz("path_abun_unstrat.tsv.gz"); rownames(pw) <- pw[[1]]; pw <- as.matrix(pw[, rownames(sd)])
pw_cpm <- sweep(pw, 2, colSums(pw), "/") * 1e6
sid_pw <- c(`ENTBACSYN-PWY` = "enterobactin biosynthesis", `AEROBACTINSYN-PWY` = "aerobactin biosynthesis",
            `PWY-5903` = "bacillibactin biosynthesis", `PWY-6409` = "pyoverdine I biosynthesis", `PWY-6375` = "desferrioxamine E biosynthesis",
            `PWY-6376` = "desferrioxamine B biosynthesis", `PWY-6407` = "yersiniabactin biosynthesis", `PWY-6408` = "pyochelin biosynthesis",
            `PWY-761` = "rhizobactin 1021 biosynthesis", `PWY-6289` = "petrobactin biosynthesis", `PWY-7577` = "ferrichrome biosynthesis")
pw_found <- intersect(names(sid_pw), rownames(pw_cpm))
pwt <- data.frame(Pathway = pw_found, Name = sid_pw[pw_found], round(pw_cpm[pw_found, , drop = FALSE], 3),
                  KW_p = sapply(pw_found, function(p) kruskal.test(pw_cpm[p, ] ~ sd$Location)$p.value), check.names = FALSE)
write.table(pwt, file.path(DIR_TAB, "picrust2_metacyc_siderophore_pathways.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(pwt[, c("Name", "KW_p")])

# ---- contributing taxa (per-ASV contributions of biosynthesis KOs) ------------------------------
ct <- rdz("KO_siderophore_contrib.tsv.gz")
ct <- merge(ct, cat_tab[, c("KO", "Category", "Role")], by.x = "function", by.y = "KO")
tax <- as.data.frame(tax_table(ps), stringsAsFactors = FALSE)
ct$Genus <- genus_label(tax[ct$taxon, ]); ct$Phylum <- tax[ct$taxon, "Phylum"]
ct$Location <- sd[ct$sample, "Location"]
bio <- ct[ct$Role == "Biosynthesis", ]
gen_contrib <- aggregate(taxon_function_abun ~ Location + Category + Genus + Phylum, bio, sum)
tot <- aggregate(taxon_function_abun ~ Location + Category, bio, sum)
gen_contrib <- merge(gen_contrib, setNames(tot, c("Location", "Category", "Total")))
gen_contrib$Share_pct <- round(100 * gen_contrib$taxon_function_abun / gen_contrib$Total, 2)
gen_contrib <- gen_contrib[order(gen_contrib$Category, gen_contrib$Location, -gen_contrib$Share_pct), ]
write.table(gen_contrib, file.path(DIR_TAB, "picrust2_siderophore_biosynthesis_contributors.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
asv_contrib <- aggregate(taxon_function_abun ~ taxon + Genus + Phylum + Category, bio, sum)
asv_contrib <- asv_contrib[order(-asv_contrib$taxon_function_abun), ]
write.table(asv_contrib, file.path(DIR_TAB, "picrust2_siderophore_biosynthesis_top_ASVs.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ---- Figure ----------------------------------------------------------------------------------
# a: category totals per location (box + points)
show_cats <- c("All biosynthesis genes", "Catecholate (enterobactin/bacillibactin)", "Salicylate-capped (mycobactin/yersiniabactin/pyochelin)",
               "Hydroxamate / NIS (aerobactin-type)", "Pyoverdine", "All uptake genes", "TonB-dependent receptors", "Fe-siderophore ABC transporter")
show_cats <- intersect(show_cats, rownames(csum))
da <- do.call(rbind, lapply(show_cats, function(cg) data.frame(Category = cg, Sample = colnames(csum), Location = sd$Location, CPM = csum[cg, ])))
da$Category <- factor(da$Category, levels = show_cats)
lab_a <- setNames(paste0(c("All biosynthesis", "Catecholate", "Salicylate-capped", "Hydroxamate / NIS", "Pyoverdine",
                           "All uptake", "TonB-dep. receptors", "Fe-sid. ABC transport")[seq_along(show_cats)],
                         "\nKW p = ", fmt_p(ctest$KW_p[match(show_cats, ctest$Category)])), show_cats)
pa <- ggplot(da, aes(Location, CPM)) +
  geom_boxplot(aes(colour = Location), fill = NA, width = 0.6, linewidth = 0.35, outlier.shape = NA) +
  geom_point(aes(fill = Location, shape = Location), size = 1.9, colour = "white", stroke = 0.3,
             position = position_jitter(width = 0.08, seed = 1)) +
  facet_wrap(~ Category, scales = "free_y", nrow = 2, labeller = labeller(Category = lab_a)) +
  scale_colour_manual(values = COL_LOCATION, guide = "none") + scale_fill_manual(values = COL_LOCATION, name = NULL) +
  scale_shape_manual(values = SHP_LOCATION, name = NULL) +
  labs(x = NULL, y = "Predicted abundance (copies per million genes)", title = "Siderophore gene groups by location") +
  theme_pub(7.5) + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), legend.position = "bottom",
                         strip.text = element_text(size = 6.5, face = "plain"))

# b: heatmap of individual biosynthesis + receptor KOs (mean CPM per location, row z-score)
hk <- kt[kt$Role %in% c("Biosynthesis", "Uptake") & rowSums(kt[, rownames(sd)]) > 0, ]
hk <- hk[order(match(hk$Category, CATS), -rowMeans(hk[, rownames(sd)])), ]
hd <- do.call(rbind, lapply(LOCATION_LEVELS, function(l) data.frame(KO = hk$KO, Label = paste0(hk$Gene, " (", hk$KO, ")", ifelse(!is.na(hk$KW_p) & hk$KW_p < 0.05, " *", "")),
                       Category = hk$Category, Location = l, Mean = hk[[paste0("Mean_CPM_", l)]], p = hk$KW_p)))
hd$z <- ave(hd$Mean, hd$KO, FUN = function(v) if (sd(v) > 0) (v - mean(v)) / sd(v) else 0)
hd$Label <- factor(hd$Label, levels = rev(unique(hd$Label)))
hd$Location <- factor(hd$Location, levels = LOCATION_LEVELS)
hd$sig <- ifelse(!is.na(hd$p) & hd$p < 0.05, "*", "")
hd$CatShort <- sub(" \\(.*", "", hd$Category)
pb <- ggplot(hd, aes(Location, Label, fill = z)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = ifelse(Mean >= 100, sprintf("%.0f", Mean), sprintf("%.1f", Mean))), size = 1.9, family = FONT, colour = "grey15") +
  facet_grid(CatShort ~ ., scales = "free_y", space = "free_y", labeller = label_wrap_gen(14)) +
  scale_fill_gradient2(low = "#2a78d6", mid = "#f3f2ee", high = "#e34948", midpoint = 0, name = "Row z-score") +
  scale_x_discrete(position = "top", labels = SHORT_LOC2) +
  labs(x = NULL, y = NULL, title = "Individual KOs (mean CPM)") +
  theme_pub(7) + theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text.x.top = element_text(size = 6, lineheight = 0.85),
                       strip.text.y = element_text(angle = 0, hjust = 0, size = 6), axis.text.y = element_text(size = 5.8))

# c: genera contributing to siderophore biosynthesis genes (all biosynthesis KOs), by location
gb <- aggregate(taxon_function_abun ~ Location + Genus, bio, sum)
gb <- merge(gb, setNames(aggregate(taxon_function_abun ~ Location, bio, sum), c("Location", "Total")))
gb$Share <- 100 * gb$taxon_function_abun / gb$Total
topg <- names(sort(tapply(gb$Share, gb$Genus, mean), decreasing = TRUE))[1:7]
gb$G <- ifelse(gb$Genus %in% topg, gb$Genus, "Others")
gb2 <- aggregate(Share ~ Location + G, gb, sum)
gb2$G <- factor(gb2$G, levels = rev(c(topg, "Others"))); gb2$Location <- factor(gb2$Location, levels = LOCATION_LEVELS)
pc <- ggplot(gb2, aes(Location, Share, fill = G)) +
  geom_col(width = 0.7, colour = "white", linewidth = 0.25) +
  scale_fill_manual(values = setNames(c(PAL8[1:7], GREY_OTHER), c(topg, "Others")), breaks = c(topg, "Others"),
                    labels = italic_labeller, name = "Genus") +
  scale_x_discrete(labels = SHORT_LOC2) +
  scale_y_continuous(expand = c(0, 0)) + coord_cartesian(ylim = c(0, 100)) +
  labs(x = NULL, y = "Share of predicted biosynthesis genes (%)", title = "Taxa carrying biosynthesis genes") +
  theme_pub(7.5) + theme(legend.text = element_text(size = 6.5))

p <- (pa / (pb | pc + plot_layout(widths = c(1)))) + plot_layout(heights = c(1, 1.6)) +
  plot_annotation(title = "PICRUSt2-predicted siderophore potential of the Arctic rhizosphere", tag_levels = "a",
                  caption = sprintf("PICRUSt2 v2.6.3 (EPA-ng placement, pruned reference; weighted NSTI %s). CPM = copies per million predicted KO copies. * KW p < 0.05 (unadjusted).",
                                    paste(round(range(nsti$weighted_NSTI), 2), collapse = "-")),
                  theme = theme(plot.title = element_text(family = FONT, face = "bold", size = 10),
                                plot.caption = element_text(family = FONT, size = 6.3, colour = "grey35")))
save_fig(p, "Fig5_PICRUSt2_siderophore_genes", 200, 250)
