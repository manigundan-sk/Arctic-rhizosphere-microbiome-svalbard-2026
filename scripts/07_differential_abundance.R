# =============================================================================
# 07_differential_abundance.R — Location-discriminant (marker) genera by five methods
#   Random forest · DESeq2 · LEfSe · ALDEx2 · LinDA
# Feature table: genus level (unassigned genera named after lowest assigned rank),
# kept if present in >= 3 samples and mean relative abundance >= 0.01%.
# Each location is contrasted against the other three (one-vs-rest), so every method
# answers the same question: "which genera are enriched in this location?"
# Output: tables/DA_*.tsv, figures/Fig6_differential_abundance.*, data/DA_results.rds
# =============================================================================
source("scripts/00_helpers.R")
suppressPackageStartupMessages({ library(randomForest); library(DESeq2); library(LinDA) })
has_aldex <- requireNamespace("ALDEx2", quietly = TRUE)
ps <- load_ps()
sd <- data.frame(sample_data(ps), check.names = FALSE)
set.seed(123)

gt <- genus_table(ps)
cnt <- gt$counts[, rownames(sd)]
rel <- sweep(cnt, 2, colSums(cnt), "/") * 100
keep <- rowSums(cnt > 0) >= 3 & rowMeans(rel) >= 0.01
cnt <- cnt[keep, ]; rel <- rel[keep, ]; info <- gt$info[rownames(cnt), ]
message("Genus-level features tested: ", nrow(cnt), " (of ", nrow(gt$counts), ")")
meanab <- sapply(LOCATION_LEVELS, function(l) rowMeans(rel[, sd$Location == l, drop = FALSE]))
ALPHA <- 0.05
res <- list()

# ---- 1. Random forest ------------------------------------------------------------------------
x <- t(rel); y <- droplevels(sd$Location)
rf <- randomForest(x, y, ntree = 5001, importance = TRUE)
oob_err <- tail(rf$err.rate[, "OOB"], 1)
perm_err <- replicate(199, { yy <- sample(y); tail(randomForest(x, yy, ntree = 501)$err.rate[, "OOB"], 1) })
rf_p <- (sum(perm_err <= oob_err) + 1) / (length(perm_err) + 1)
imp <- importance(rf, type = 1, scale = FALSE)                # MeanDecreaseAccuracy (overall)
imp_cls <- importance(rf, scale = FALSE)[, LOCATION_LEVELS]    # class-specific MDA
rf_tab <- data.frame(Feature = rownames(imp), MDA = imp[, 1], imp_cls, check.names = FALSE,
                     Enriched_in = LOCATION_LEVELS[apply(meanab[rownames(imp), ], 1, which.max)])
rf_tab <- rf_tab[order(-rf_tab$MDA), ]
rf_tab$Rank <- seq_len(nrow(rf_tab))
rf_tab$Selected <- rf_tab$Rank <= 20 & rf_tab$MDA > 0
write.table(rf_tab, file.path(DIR_TAB, "DA_random_forest.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cm <- rf$confusion
write.table(data.frame(True = rownames(cm), cm, check.names = FALSE), file.path(DIR_TAB, "DA_random_forest_confusion.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
res$RF <- data.frame(Feature = rf_tab$Feature[rf_tab$Selected], Location = rf_tab$Enriched_in[rf_tab$Selected])
cat(sprintf("Random forest OOB error = %.1f%% (permutation p = %.3f)\n", 100 * oob_err, rf_p))

# ---- one-vs-rest helper ---------------------------------------------------------------------
ovr <- function(l) factor(ifelse(sd$Location == l, "in", "rest"), levels = c("rest", "in"))

# ---- 2. DESeq2 ------------------------------------------------------------------------------
ds <- do.call(rbind, lapply(LOCATION_LEVELS, function(l) {
  cd <- data.frame(grp = ovr(l), row.names = rownames(sd))
  dds <- DESeqDataSetFromMatrix(cnt, cd, ~ grp)
  dds <- DESeq(dds, sfType = "poscounts", quiet = TRUE, fitType = "local")
  r <- as.data.frame(results(dds, name = "grp_in_vs_rest", alpha = ALPHA))
  data.frame(Location = l, Feature = rownames(r), log2FC = r$log2FoldChange, p = r$pvalue, padj = r$padj)
}))
write.table(ds, file.path(DIR_TAB, "DA_DESeq2_one_vs_rest.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
res$DESeq2 <- ds[!is.na(ds$padj) & ds$padj < ALPHA & ds$log2FC > 1, c("Feature", "Location")]
dep <- list(DESeq2 = ds[!is.na(ds$padj) & ds$padj < ALPHA & ds$log2FC < -1, c("Feature", "Location", "log2FC", "padj")])

# ---- 3. LEfSe (Segata et al. 2011; python LEfSe 1.1.2, one-against-all) ---------------------
lef_dir <- file.path(DIR_TAB, "lefse"); dir.create(lef_dir, showWarnings = FALSE)
lin <- paste0("k__Bacteria|p__", info$Phylum, "|c__", info$Class, "|o__", info$Order, "|f__", info$Family,
              "|g__", gsub("[|]", "_", info$Feature))
lin <- gsub(" ", "_", gsub("[()]", "", gsub("__Un_classified", "__unclassified", lin)))
lmat <- rbind(Location = gsub(" ", "_", gsub("[()]", "", as.character(sd$Location))),
              Sample = rownames(sd), round(rel / 100, 8))
rownames(lmat)[-(1:2)] <- lin
write.table(lmat, file.path(lef_dir, "lefse_input.txt"), sep = "\t", quote = FALSE, col.names = FALSE)
# LEfSe 1.1.2 with a two-line patch for rpy2 >= 3.5 (LDA means read via R; see README)
Sys.setenv(PYTHONPATH = "/opt/lefse_patched")
py <- "python3.12"
system2(py, c("-m lefse.lefse_format_input", file.path(lef_dir, "lefse_input.txt"), file.path(lef_dir, "lefse.in"),
              "-c 1 -u 2 -o 1000000"), stdout = FALSE)
system2(py, c("-m lefse.lefse_run", file.path(lef_dir, "lefse.in"), file.path(lef_dir, "lefse_result.res"),
              "-l 2 -a 0.05 -w 0.05 -y 0"), stdout = FALSE)
lr <- read.delim(file.path(lef_dir, "lefse_result.res"), header = FALSE, col.names = c("Taxon", "logMaxMean", "Class", "LDA", "p"))
lr <- lr[!is.na(lr$LDA) & lr$Class != "", ]
lr$Rank <- sub(".*\\.([a-z])__[^.]*$", "\\1", lr$Taxon)
lr$Feature_clean <- sub(".*\\.g__", "", lr$Taxon)
loc_key <- setNames(LOCATION_LEVELS, gsub(" ", "_", gsub("[()]", "", LOCATION_LEVELS)))
lr$Location <- loc_key[lr$Class]
write.table(lr[order(lr$Location, -lr$LDA), ], file.path(DIR_TAB, "DA_LEfSe_all_levels.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
norm <- function(z) gsub("[^A-Za-z0-9]", "_", z)
feat_key <- setNames(info$Feature, norm(gsub("[()]", "", gsub(" ", "_", info$Feature))))
lg <- lr[grepl("\\.g__", lr$Taxon), ]
res$LEfSe <- data.frame(Feature = unname(feat_key[norm(lg$Feature_clean)]), Location = lg$Location)
res$LEfSe <- res$LEfSe[!is.na(res$LEfSe$Feature), ]

# ---- 4. ALDEx2 ---------------------------------------------------------------------------------
if (has_aldex) {
  suppressPackageStartupMessages(library(ALDEx2))
  al <- do.call(rbind, lapply(LOCATION_LEVELS, function(l) {
    g <- as.character(ovr(l))
    cl <- aldex.clr(cnt, g, mc.samples = 128, denom = "all", verbose = FALSE)
    tt <- aldex.ttest(cl, paired.test = FALSE, verbose = FALSE); ef <- aldex.effect(cl, verbose = FALSE)
    # effect is (second level - first level) in alphabetical order: "in" vs "rest" -> negate so positive = enriched in l
    data.frame(Location = l, Feature = rownames(tt), effect = -ef$effect, diff_btw = -ef$diff.btw,
               we_p = tt$we.ep, we_BH = tt$we.eBH, wi_p = tt$wi.ep, wi_BH = tt$wi.eBH)
  }))
  kw <- aldex.kw(aldex.clr(cnt, as.character(sd$Location), mc.samples = 128, denom = "all", verbose = FALSE))
  write.table(data.frame(Feature = rownames(kw), kw), file.path(DIR_TAB, "DA_ALDEx2_kruskal_glm.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(al, file.path(DIR_TAB, "DA_ALDEx2_one_vs_rest.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  res$ALDEx2 <- al[(al$we_BH < ALPHA | al$wi_BH < ALPHA) & al$effect > 0, c("Feature", "Location")]
  dep$ALDEx2 <- setNames(al[(al$we_BH < ALPHA | al$wi_BH < ALPHA) & al$effect < 0, c("Feature", "Location", "effect", "we_BH")],
                         c("Feature", "Location", "log2FC", "padj"))
}

# ---- 5. LinDA ----------------------------------------------------------------------------------
li <- do.call(rbind, lapply(LOCATION_LEVELS, function(l) {
  m <- data.frame(grp = ovr(l), row.names = rownames(sd))
  o <- linda(cnt, m, formula = "~grp", alpha = ALPHA, prev.cut = 0, lib.cut = 1, winsor.quan = 0.97)
  r <- o$output[[1]]
  data.frame(Location = l, Feature = rownames(r), log2FC = r$log2FoldChange, p = r$pvalue, padj = r$padj)
}))
write.table(li, file.path(DIR_TAB, "DA_LinDA_one_vs_rest.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
res$LinDA <- li[li$padj < ALPHA & li$log2FC > 0, c("Feature", "Location")]
dep$LinDA <- li[li$padj < ALPHA & li$log2FC < 0, c("Feature", "Location", "log2FC", "padj")]
depl <- do.call(rbind, lapply(names(dep), function(m) if (nrow(dep[[m]])) data.frame(Method = m, dep[[m]])))
if (!is.null(depl)) write.table(depl, file.path(DIR_TAB, "DA_depleted_one_vs_rest.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ---- Consensus ------------------------------------------------------------------------------
methods <- c("RF", "DESeq2", "LEfSe", "ALDEx2", "LinDA")
long <- do.call(rbind, lapply(names(res), function(m) if (nrow(res[[m]])) data.frame(Method = m, res[[m]])))
cons <- aggregate(Method ~ Feature + Location, long, function(v) paste(sort(unique(v)), collapse = ", "))
cons$n_methods <- sapply(strsplit(cons$Method, ", "), length)
cons <- merge(cons, data.frame(Feature = rownames(meanab), round(meanab, 3), check.names = FALSE), by = "Feature")
cons <- merge(cons, info[, c("Feature", "Phylum", "Family")], by = "Feature")
cons <- cons[order(cons$Location, -cons$n_methods), ]
write.table(cons, file.path(DIR_TAB, "DA_consensus_markers.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
summary_tab <- as.data.frame.matrix(table(factor(long$Method, levels = methods), factor(long$Location, levels = LOCATION_LEVELS)))
write.table(data.frame(Method = rownames(summary_tab), summary_tab, check.names = FALSE),
            file.path(DIR_TAB, "DA_method_counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
saveRDS(list(res = res, dep = depl, cons = cons, rf = list(oob = oob_err, p = rf_p, confusion = cm), n_features = nrow(cnt),
             meanab = meanab, info = info, has_aldex = has_aldex), file.path(DIR_DATA, "DA_results.rds"))
print(summary_tab); print(table(cons$Location, cons$n_methods))

# ---- Figure: (a) RF importance top 20 · (b) consensus dot-matrix of markers found by >= 2 methods
top <- head(rf_tab, 20)
top$Feature <- factor(top$Feature, levels = rev(top$Feature))
top$Enriched_in <- factor(top$Enriched_in, levels = LOCATION_LEVELS)
pa <- ggplot(top, aes(MDA, Feature)) +
  geom_segment(aes(x = 0, xend = MDA, yend = Feature), colour = "grey75", linewidth = 0.4) +
  geom_point(aes(fill = Enriched_in, shape = Enriched_in), size = 2.6, colour = "white", stroke = 0.4) +
  scale_fill_manual(values = COL_LOCATION, name = "Highest mean in", drop = FALSE) +
  scale_shape_manual(values = SHP_LOCATION, name = "Highest mean in", drop = FALSE) +
  scale_y_discrete(labels = italic_labeller) +
  labs(x = "Mean decrease in accuracy", y = NULL,
       title = "Random forest (top 20)",
       subtitle = sprintf("OOB error %.1f%%, permutation p = %s\n%d genera tested", 100 * oob_err, fmt_p(rf_p), nrow(cnt))) +
  theme_pub(8) + theme(legend.position = "bottom", legend.direction = "vertical", plot.title.position = "plot",
                       plot.subtitle = element_text(size = 7, colour = "grey30"))

cs <- cons[cons$n_methods >= 2, ]
if (nrow(cs) == 0) cs <- cons
cs <- cs[order(factor(cs$Location, levels = LOCATION_LEVELS), -cs$n_methods), ]
grid <- expand.grid(Feature = unique(cs$Feature), Method = methods, stringsAsFactors = FALSE)
grid$hit <- mapply(function(f, m) any(long$Feature == f & long$Method == m), grid$Feature, grid$Method)
grid$Loc <- cs$Location[match(grid$Feature, cs$Feature)]
grid$Feature <- factor(grid$Feature, levels = rev(unique(cs$Feature)))
grid$Method <- factor(grid$Method, levels = methods)
grid$Loc <- factor(grid$Loc, levels = LOCATION_LEVELS)
ab <- data.frame(Feature = rep(unique(cs$Feature), length(LOCATION_LEVELS)), Location = rep(LOCATION_LEVELS, each = length(unique(cs$Feature))))
ab$val <- mapply(function(f, l) meanab[f, l], ab$Feature, ab$Location)
ab$z <- ave(ab$val, ab$Feature, FUN = function(v) if (sd(v) > 0) (v - mean(v)) / sd(v) else 0)
ab$Feature <- factor(ab$Feature, levels = levels(grid$Feature)); ab$Location <- factor(ab$Location, levels = LOCATION_LEVELS)
pb1 <- ggplot(grid, aes(Method, Feature)) +
  geom_point(data = grid[!grid$hit, ], colour = "grey88", size = 2) +
  geom_point(data = grid[grid$hit, ], aes(fill = Loc, shape = Loc), colour = "white", size = 2.8, stroke = 0.4) +
  scale_fill_manual(values = COL_LOCATION, guide = "none") + scale_shape_manual(values = SHP_LOCATION, guide = "none") +
  scale_y_discrete(labels = italic_labeller) + scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL, title = "Markers found by >= 2 methods") +
  theme_pub(8) + theme(axis.line = element_blank(), axis.ticks = element_blank(), plot.title.position = "plot",
                       axis.text.x.top = element_text(angle = 40, hjust = 0))
pb2 <- ggplot(ab, aes(Location, Feature, fill = z)) +
  geom_tile(colour = "white", linewidth = 0.5) +
  scale_fill_gradient2(low = "#2a78d6", mid = "#f3f2ee", high = "#e34948", midpoint = 0, name = "Row z-score\n(mean %)") +
  scale_x_discrete(position = "top", labels = SHORT_LOC) +
  labs(x = NULL, y = NULL) +
  theme_pub(8) + theme(axis.text.y = element_blank(), axis.line = element_blank(), axis.ticks = element_blank(),
                       axis.text.x.top = element_text(size = 6.5, angle = 40, hjust = 0))
p <- pa + (pb1 + pb2 + plot_layout(widths = c(1.4, 1))) + plot_layout(widths = c(1, 1.5)) +
  plot_annotation(title = "Location-discriminant rhizosphere genera", tag_levels = list(c("a", "b", "")),
                  caption = paste0("One-vs-rest contrasts. DESeq2 padj < 0.05 and log2FC > 1; LEfSe LDA > 2, p < 0.05; ALDEx2 BH < 0.05, effect > 0;\n",
                                   "LinDA padj < 0.05; RF = top 20 by mean decrease in accuracy. Filled symbols = enriched in that location."),
                  theme = theme(plot.title = element_text(family = FONT, face = "bold", size = 10),
                                plot.caption = element_text(family = FONT, size = 6.5, colour = "grey35", hjust = 0)))
save_fig(p, "Fig4_location_discriminant_genera", 200, max(120, 40 + 4.2 * length(unique(cs$Feature))))
