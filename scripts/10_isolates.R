# =============================================================================
# 10_isolates.R — Culturable bacteria: isolate counts, colony morphology and pigmentation
# Input: data/isolates_psychrophiles.xlsx, data/isolates_mesophiles.xlsx (student data);
#        sample -> location from tables/Rhizosphere_sample_metadata.tsv (19 samples, 4 locations)
# Output: figures/FigS7_culturable_bacteria.*, tables/isolates_*.tsv
# NOTE: the workbooks contain no siderophore (CAS) data — see tables/isolates_data_check.tsv
# =============================================================================
source("scripts/00_helpers.R")
suppressPackageStartupMessages(library(openxlsx))

rd <- function(f, g) { d <- read.xlsx(file.path(DIR_DATA, f), check.names = FALSE, sep.names = " "); d$Group <- g; d }
iso <- rbind(rd("isolates_psychrophiles.xlsx", "Psychrotolerant (cold-incubated)"),
             rd("isolates_mesophiles.xlsx", "Mesophilic (warm-incubated)"))
names(iso) <- gsub(" ", "_", names(iso))
md20 <- read.delim(file.path(DIR_TAB, "Rhizosphere_sample_metadata.tsv"), check.names = FALSE)
loc_of <- setNames(LOCATION_LEVELS[match(md20$Location, LOCATION_LEVELS)], md20$Sample)   # 19 samples, 4 locations
iso$Location <- factor(loc_of[iso$Sample_Number], levels = LOCATION_LEVELS)
iso$In_microbiome <- iso$Sample_Number %in% names(loc_of)
iso$Group <- factor(iso$Group, levels = c("Psychrotolerant (cold-incubated)", "Mesophilic (warm-incubated)"))
stopifnot(!anyNA(iso$Location[iso$In_microbiome]))   # S9 isolates (excluded sample) have no location
n_all <- nrow(iso)
iso <- droplevels(iso[iso$In_microbiome, ])                  # all 19 samples of the 16S study
iso$Location <- factor(as.character(iso$Location), levels = LOCATION_LEVELS)
message("Isolates kept (19 microbiome samples): ", nrow(iso), " of ", n_all)
write.table(iso, file.path(DIR_TAB, "isolates_all_records.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ---- counts ------------------------------------------------------------------------------------
by_sample <- as.data.frame.matrix(table(iso$Sample_Number, iso$Group))
by_sample <- data.frame(Sample = rownames(by_sample), Location = loc_of[rownames(by_sample)], by_sample,
                        Total = rowSums(by_sample), check.names = FALSE)
by_sample <- by_sample[order(by_sample$Location, as.numeric(sub("S", "", by_sample$Sample))), ]
write.table(by_sample, file.path(DIR_TAB, "isolates_per_sample.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
by_loc <- aggregate(cbind(Psychro = Group == levels(Group)[1], Meso = Group == levels(Group)[2],
                          SolPig = Soluble_Pigment == "Yes", RevPig = Reverse_Soluble_Pigment == "Yes") ~ Location,
                    iso, sum)
by_loc$Samples <- as.integer(tapply(iso$Sample_Number, iso$Location, function(x) length(unique(x)))[as.character(by_loc$Location)])
by_loc$Total <- by_loc$Psychro + by_loc$Meso
by_loc$Pct_soluble_pigment <- round(100 * by_loc$SolPig / by_loc$Total, 1)
by_loc$Pct_reverse_pigment <- round(100 * by_loc$RevPig / by_loc$Total, 1)
by_loc$Isolates_per_sample <- round(by_loc$Total / by_loc$Samples, 1)
write.table(by_loc, file.path(DIR_TAB, "isolates_per_location.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(by_loc)

# ---- tests (four rhizosphere locations) ---------------------------
sub3 <- droplevels(iso[iso$Location %in% LOCATION_LEVELS, ])
traits <- c("Margin", "Colour", "Elevation", "Texture", "Shape", "Soluble_Pigment", "Reverse_Soluble_Pigment")
tests <- do.call(rbind, lapply(traits, function(t) {
  ct_loc <- suppressWarnings(chisq.test(table(sub3[[t]], sub3$Location)))
  ct_grp <- suppressWarnings(chisq.test(table(iso[[t]], iso$Group)))
  gof <- chisq.test(table(iso[[t]]))                          # uniformity check across categories
  data.frame(Trait = t, Categories = length(unique(iso[[t]])),
             Location_chi2 = unname(ct_loc$statistic), Location_df = unname(ct_loc$parameter), Location_p = ct_loc$p.value,
             TempGroup_chi2 = unname(ct_grp$statistic), TempGroup_p = ct_grp$p.value,
             Uniform_GOF_chi2 = unname(gof$statistic), Uniform_GOF_p = gof$p.value)
}))
tests$Location_p_BH <- p.adjust(tests$Location_p, "BH"); tests$TempGroup_p_BH <- p.adjust(tests$TempGroup_p, "BH")
write.table(tests, file.path(DIR_TAB, "isolates_trait_tests.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(tests[, c("Trait", "Location_p", "TempGroup_p", "Uniform_GOF_p")])
write.table(data.frame(Check = c("Siderophore (CAS) assay columns present", "Isolate identification (16S rRNA) present",
                                 "Morphology categories close to uniform (GOF p > 0.05)"),
                       Result = c(any(grepl("sidero|CAS", names(iso), ignore.case = TRUE)),
                                  any(grepl("16S|identif|genus|species", names(iso), ignore.case = TRUE)),
                                  paste(sum(tests$Uniform_GOF_p[1:5] > 0.05), "of 5 morphology traits"))),
            file.path(DIR_TAB, "isolates_data_check.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ---- figure -------------------------------------------------------------------------------------
LOC4 <- LOCATION_LEVELS
SHORT <- SHORT_LOC2
GRP_COL <- setNames(c(PAL8[1], PAL8[2]), levels(iso$Group))
bs <- do.call(rbind, lapply(levels(iso$Group), function(g) data.frame(Sample = by_sample$Sample, Location = by_sample$Location,
                                                                       Group = g, n = by_sample[[g]])))
bs$Sample <- factor(bs$Sample, levels = by_sample$Sample); bs$Group <- factor(bs$Group, levels = levels(iso$Group))
bs$Location <- factor(bs$Location, levels = LOC4)
pa <- ggplot(bs, aes(Sample, n, fill = Group)) +
  geom_col(width = 0.75, colour = "white", linewidth = 0.2) +
  facet_grid(~ Location, scales = "free_x", space = "free_x", labeller = labeller(Location = SHORT_LOC)) +
  scale_fill_manual(values = GRP_COL, name = NULL) + scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = NULL, y = "Isolates (n)", title = "Isolates recovered per sample") +
  theme_pub(8) + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, size = 6.5), legend.position = "top",
                       strip.text = element_text(size = 6.5), panel.spacing.x = unit(1, "mm"))

pig <- aggregate(cbind(Soluble = Soluble_Pigment == "Yes", Reverse = Reverse_Soluble_Pigment == "Yes") ~ Location + Group, iso, mean)
pig <- rbind(data.frame(pig[, 1:2], Trait = "Soluble pigment", pct = 100 * pig$Soluble),
             data.frame(pig[, 1:2], Trait = "Reverse-side pigment", pct = 100 * pig$Reverse))
pig$Location <- factor(pig$Location, levels = LOC4)
pb <- ggplot(pig, aes(Location, pct, fill = Group)) +
  geom_col(position = position_dodge(0.8), width = 0.75) +
  geom_text(aes(label = round(pct)), position = position_dodge(0.8), vjust = -0.4, size = 2.2, family = FONT, colour = "grey25") +
  facet_wrap(~ Trait) + scale_fill_manual(values = GRP_COL, guide = "none") +
  scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.05))) +
  scale_x_discrete(labels = SHORT) +
  labs(x = NULL, y = "Isolates (%)", title = "Pigment-producing isolates") +
  theme_pub(8) + theme(axis.text.x = element_text(size = 6.5))

COLONY_COL <- c(Red = "#c0392b", Pink = "#e87ba4", Orange = "#eb6834", Yellow = "#eda100", Cream = "#e9dfc2", White = "#f5f5f0", Brown = "#8d5a3b")
cc <- as.data.frame(prop.table(table(iso$Location, iso$Colour), 1)); names(cc) <- c("Location", "Colour", "p")
cc$Colour <- factor(cc$Colour, levels = names(COLONY_COL))
pc <- ggplot(cc, aes(Location, 100 * p, fill = Colour)) +
  geom_col(width = 0.7, colour = "grey60", linewidth = 0.15) +
  scale_fill_manual(values = COLONY_COL, name = "Colony colour") +
  scale_x_discrete(labels = SHORT) +
  scale_y_continuous(expand = c(0, 0)) +
  labs(x = NULL, y = "Isolates (%)", title = "Colony colour") + theme_pub(8) + theme(axis.text.x = element_text(size = 6.5))

mt <- do.call(rbind, lapply(c("Margin", "Elevation", "Texture", "Shape"), function(t) {
  x <- as.data.frame(prop.table(table(iso$Group, iso[[t]]), 1)); names(x) <- c("Group", "State", "p"); x$Trait <- t; x }))
mt$label <- paste0(mt$State)
pd <- ggplot(mt, aes(100 * p, reorder(State, p), fill = Group)) +
  geom_col(position = position_dodge(0.8), width = 0.75) +
  facet_wrap(~ Trait, scales = "free_y", nrow = 1) +
  scale_fill_manual(values = GRP_COL, guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(x = "Isolates (%)", y = NULL, title = "Colony morphology") + theme_pub(8)

p <- pa / (pb | pc) / pd + plot_layout(heights = c(1, 1, 0.9)) +
  plot_annotation(title = paste0("Culturable bacteria from the 19 rhizosphere samples (n = ", format(nrow(iso), big.mark = ","), " isolates)"), tag_levels = "a",
                  caption = "Psychrotolerant = isolated at 4 \u00b0C; mesophilic = isolated at 27 \u00b0C (TSA, NA, AIA and LB-CAS media).",
                  theme = theme(plot.title = element_text(family = FONT, face = "bold", size = 10),
                                plot.caption = element_text(family = FONT, size = 6.5, colour = "grey35")))
save_fig(p, "FigS7_culturable_bacteria", 190, 210)
