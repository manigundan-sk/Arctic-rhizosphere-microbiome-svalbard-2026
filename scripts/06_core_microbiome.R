# =============================================================================
# 06_core_microbiome.R — Core microbiome of each sampling location
# Core ASV of a location = detected (>= 0.01% relative abundance) in >= 75% of that
# location's samples (3 of 4, 3 of 4, 5 of 6, 4 of 5). Overall core = >= 75% of all 19 samples.
# The strict 100%-prevalence counts are reported alongside (core_summary.tsv).
# Output: figures/Fig5_core_microbiome.*, tables/core_*.tsv, data/core_sets.rds
# =============================================================================
source("scripts/00_helpers.R")
ps <- load_ps()
sd <- data.frame(sample_data(ps), check.names = FALSE)
cnt <- as(otu_table(ps), "matrix"); if (!taxa_are_rows(ps)) cnt <- t(cnt)
rel <- sweep(cnt, 2, colSums(cnt), "/") * 100
tax <- as.data.frame(tax_table(ps), stringsAsFactors = FALSE)
tax$Genus_label <- genus_label(tax)
DET <- 0.01                                                     # detection limit, % relative abundance
PREV <- 0.75                                                    # prevalence threshold

present <- rel >= DET
prev <- sapply(LOCATION_LEVELS, function(l) rowMeans(present[, sd$Location == l, drop = FALSE]))
meanab <- sapply(LOCATION_LEVELS, function(l) rowMeans(rel[, sd$Location == l, drop = FALSE]))
core <- prev >= PREV                                            # ASV x location logical
overall_core <- rowMeans(present) >= PREV
strict <- prev == 1

sets <- lapply(LOCATION_LEVELS, function(l) rownames(core)[core[, l]]); names(sets) <- LOCATION_LEVELS
saveRDS(list(sets = sets, overall = names(which(overall_core)), detection = DET, prevalence = PREV), file.path(DIR_DATA, "core_sets.rds"))

# ---- membership categories (for Venn) --------------------------------------------------
memb <- apply(core, 1, function(r) paste(LOCATION_LEVELS[r], collapse = " & "))
memb[memb == ""] <- NA
core_tab <- data.frame(ASV_ID = rownames(core), tax[rownames(core), c("Phylum", "Class", "Order", "Family", "Genus_label")],
                       Core_in = memb, Core_all_samples = overall_core,
                       setNames(as.data.frame(round(prev, 2)), paste0("Prevalence_", LOCATION_LEVELS)),
                       setNames(as.data.frame(round(meanab, 4)), paste0("MeanRelAb_pct_", LOCATION_LEVELS)),
                       check.names = FALSE)
core_tab <- core_tab[!is.na(core_tab$Core_in), ]
core_tab <- core_tab[order(core_tab$Core_in, -rowMeans(meanab[core_tab$ASV_ID, , drop = FALSE])), ]
write.table(core_tab, file.path(DIR_TAB, "core_ASVs_by_location.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# Genus-level summary: number of core ASVs and summed mean abundance per location
gsum <- do.call(rbind, lapply(LOCATION_LEVELS, function(l) {
  ids <- sets[[l]]; if (!length(ids)) return(NULL)
  agg <- aggregate(meanab[ids, l], by = list(Genus = tax[ids, "Genus_label"]), FUN = sum)
  n <- table(tax[ids, "Genus_label"])
  data.frame(Location = l, Genus = agg$Genus, Core_ASVs = as.integer(n[agg$Genus]), MeanRelAb_pct = round(agg$x, 3))
}))
gsum <- gsum[order(gsum$Location, -gsum$MeanRelAb_pct), ]
write.table(gsum, file.path(DIR_TAB, "core_genera_by_location.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# Share of each sample's reads belonging to its location's core
share <- data.frame(Sample = rownames(sd), Location = sd$Location,
                    Core_ASVs_of_location = sapply(rownames(sd), function(s) length(sets[[as.character(sd[s, "Location"])]])),
                    Pct_reads_in_location_core = sapply(rownames(sd), function(s) sum(rel[sets[[as.character(sd[s, "Location"])]], s])),
                    Pct_reads_in_overall_core = colSums(rel[overall_core, , drop = FALSE]))
write.table(share, file.path(DIR_TAB, "core_share_per_sample.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

summ <- data.frame(Location = LOCATION_LEVELS, n_samples = as.integer(table(sd$Location)[LOCATION_LEVELS]),
                   Core_ASVs = sapply(sets, length),
                   Unique_core_ASVs = sapply(LOCATION_LEVELS, function(l) sum(memb == l, na.rm = TRUE)),
                   Strict_core_ASVs_100pct = colSums(strict)[LOCATION_LEVELS],
                   Mean_pct_reads_in_core = sapply(LOCATION_LEVELS, function(l) mean(share$Pct_reads_in_location_core[share$Location == l])))
write.table(summ, file.path(DIR_TAB, "core_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(summ); cat("Overall core (>=75% of all samples):", sum(overall_core), "ASVs; strict 100%:", sum(rowMeans(present) == 1), "\n")

# ---- Figure ------------------------------------------------------------------------------------
# a: UpSet-style intersection plot of core ASVs among the four locations
cc <- core[rowSums(core) > 0, , drop = FALSE]
key <- apply(cc, 1, function(r) paste(as.integer(r), collapse = ""))
ints <- sort(table(key), decreasing = TRUE)
ints <- ints[order(-as.integer(ints))]
idf <- data.frame(key = names(ints), n = as.integer(ints), x = seq_along(ints))
dots <- do.call(rbind, lapply(seq_len(nrow(idf)), function(i) data.frame(x = i, set = seq_along(LOCATION_LEVELS),
          on = strsplit(idf$key[i], "")[[1]] == "1")))
dots$Location <- factor(LOCATION_LEVELS[dots$set], levels = LOCATION_LEVELS)
segs <- do.call(rbind, lapply(split(dots[dots$on, ], dots$x[dots$on]), function(d) data.frame(x = d$x[1], y = min(d$set), yend = max(d$set))))
setsz <- data.frame(set = seq_along(LOCATION_LEVELS), Location = factor(LOCATION_LEVELS, levels = LOCATION_LEVELS), n = sapply(sets, length))
pa_bar <- ggplot(idf, aes(x, n)) + geom_col(width = 0.65, fill = "grey30") +
  geom_text(aes(label = n), vjust = -0.3, size = 2.2, family = FONT, colour = "grey20") +
  scale_x_continuous(limits = c(0.4, nrow(idf) + 0.6), expand = c(0, 0)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(x = NULL, y = "Core ASVs in\nintersection", title = "Shared core ASVs") +
  theme_pub(8) + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.line.x = element_blank())
pa_dot <- ggplot() +
  geom_segment(data = segs, aes(x = x, xend = x, y = y, yend = yend), linewidth = 0.6, colour = "grey30") +
  geom_point(data = dots, aes(x, set, colour = ifelse(on, as.character(Location), "off")), size = 2.3) +
  scale_colour_manual(values = c(COL_LOCATION, off = "grey88"), guide = "none") +
  scale_y_continuous(breaks = seq_along(LOCATION_LEVELS), labels = paste0(SHORT_LOC, " (", sapply(sets, length), ")"),
                     trans = "reverse", expand = expansion(add = 0.5)) +
  scale_x_continuous(limits = c(0.4, nrow(idf) + 0.6), expand = c(0, 0)) +
  labs(x = NULL, y = NULL) + theme_pub(8) +
  theme(axis.text.x = element_blank(), axis.ticks = element_blank(), axis.line = element_blank())
pa <- wrap_elements(full = pa_bar / pa_dot + plot_layout(heights = c(1.4, 1)))

# b: top core genera per location (summed mean relative abundance of core ASVs)
topg <- do.call(rbind, lapply(split(gsum, gsum$Location), function(d) head(d[order(-d$MeanRelAb_pct), ], 10)))
topg$Location <- factor(topg$Location, levels = LOCATION_LEVELS)
topg$ord <- paste(topg$Location, topg$Genus, sep = "__")
topg$ord <- factor(topg$ord, levels = rev(topg$ord[order(topg$Location, -topg$MeanRelAb_pct)]))
pb <- ggplot(topg, aes(MeanRelAb_pct, ord, fill = Location)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = sprintf("%.1f", MeanRelAb_pct)), hjust = -0.15, size = 2.3, family = FONT, colour = "grey25") +
  facet_grid(Location ~ ., scales = "free_y", space = "free_y", labeller = labeller(Location = SHORT_LOC)) +
  scale_y_discrete(labels = function(x) parse(text = taxon_label(sub(".*__", "", x)))) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.15))) +
  scale_fill_manual(values = COL_LOCATION, guide = "none") +
  labs(x = "Mean relative abundance of core ASVs (%)", y = NULL, title = "Top 10 core genera per location") +
  theme_pub(8) + theme(strip.text.y = element_text(angle = 0, hjust = 0, size = 7))

# c: share of reads in location core per sample
share$Sample <- factor(share$Sample, levels = rownames(sd)[order(sd$Location, as.numeric(sub("\\D+", "", rownames(sd))))])
pc <- ggplot(share, aes(Sample, Pct_reads_in_location_core, fill = Location, shape = Location)) +
  geom_col(width = 0.7) +
  geom_point(aes(y = Pct_reads_in_overall_core), size = 2.2, colour = "grey15", fill = "white", shape = 23, show.legend = FALSE) +
  scale_fill_manual(values = COL_LOCATION, name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05)), limits = c(0, 100)) +
  labs(x = NULL, y = "Reads in core (%)", title = "Share of reads in the location core",
       subtitle = paste0("Bars: location core; diamonds: overall core (all ", nrow(sd), " samples)")) +
  theme_pub(8) + guides(fill = guide_legend(nrow = 2)) + theme(legend.position = "bottom", axis.text.x = element_text(angle = 90, vjust = 0.5, size = 6.5), plot.subtitle = element_text(size = 7, colour = "grey30"))

p <- (pa | pc) / pb + plot_layout(heights = c(1, 1.9)) +
  plot_annotation(title = "Core rhizosphere microbiome of each sampling location", tag_levels = "a",
                  caption = paste0("Core ASV = detected (>= ", DET, "% relative abundance) in >= 75% of the samples of a location (n = ", n_str(sd), "); overall core = >= 75% of all ", nrow(sd), " samples."),
                  theme = theme(plot.title = element_text(family = FONT, face = "bold", size = 10),
                                plot.caption = element_text(family = FONT, size = 7, colour = "grey35")))
p <- p & theme(plot.tag = element_text(family = FONT, face = "bold", size = 12))
save_fig(p, "Fig3_core_microbiome", 190, 250)

# ---- sensitivity: core size at lower prevalence thresholds ---------------------------------------
sens <- do.call(rbind, lapply(c(0.5, 0.6, 0.75, 1), function(pv) data.frame(Prevalence = pv,
  t(sapply(LOCATION_LEVELS, function(l) sum(prev[, l] >= pv))), Overall = sum(rowMeans(present) >= pv), check.names = FALSE)))
write.table(sens, file.path(DIR_TAB, "core_sensitivity_prevalence.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(sens)
