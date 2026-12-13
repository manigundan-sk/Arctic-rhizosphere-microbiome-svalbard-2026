# =============================================================================
# 02_rarefaction_curve.R — ASV rarefaction curves (vegan::rarecurve) per sample,
# coloured by sampling location; dashed line = rarefaction depth used for alpha diversity.
# Output: figures/Fig1_rarefaction_curve.(jpg|svg), tables/rarefaction_curve_data.tsv
# =============================================================================
source("scripts/00_helpers.R")
ps <- load_ps()
sd <- data.frame(sample_data(ps), check.names = FALSE)
m <- as(otu_table(ps), "matrix"); if (taxa_are_rows(ps)) m <- t(m)
depth <- min(rowSums(m))

rc <- rarecurve(m, step = 250, tidy = TRUE)                  # columns: Site, Sample (depth), Species
names(rc) <- c("Sample", "Reads", "ASVs")
rc$Location <- sd[as.character(rc$Sample), "Location"]
write.table(rc, file.path(DIR_TAB, "rarefaction_curve_data.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

ends <- do.call(rbind, lapply(split(rc, rc$Sample), function(x) x[which.max(x$Reads), ]))

p <- ggplot(rc, aes(Reads, ASVs, group = Sample, colour = Location)) +
  geom_vline(xintercept = depth, linetype = "dashed", linewidth = 0.35, colour = "grey45") +
  annotate("text", x = depth, y = max(rc$ASVs) * 1.02, label = paste0("Rarefied depth = ", format(depth, big.mark = ",")),
           hjust = -0.05, vjust = 0, size = 2.6, family = FONT, colour = "grey30") +
  geom_line(linewidth = 0.6) +
  geom_point(data = ends, aes(fill = Location, shape = Location), colour = "white", size = 2.4, stroke = 0.4) +
  geom_text_repel(data = ends, aes(label = Sample), size = 2.5, family = FONT, show.legend = FALSE, colour = "grey25",
                  direction = "y", nudge_x = 1200, hjust = 0, segment.size = 0.25, seed = 1) +
  scale_colour_manual(values = COL_LOCATION, name = NULL) +
  scale_fill_manual(values = COL_LOCATION, name = NULL) +
  scale_shape_manual(values = SHP_LOCATION, name = NULL) +
  scale_x_continuous(labels = scales::comma, expand = expansion(mult = c(0.01, 0.08))) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(x = "Number of reads", y = "Observed ASVs",
       title = "Rarefaction curves of Arctic rhizosphere samples") +
  theme_pub() + theme(legend.position = "bottom")
save_fig(p, "FigS1_rarefaction_curves", 150, 115)
