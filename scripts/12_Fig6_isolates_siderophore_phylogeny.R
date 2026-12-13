# =============================================================================
# 12_Fig6_isolates_siderophore_phylogeny.R — Fig. 6: siderophore-producing isolates
#  a  CAS-agar screening of isolates from the 19 microbiome samples (halo grade, by location)
#  b  Siderophore assays of the selected isolates (CAS shuttle, Arnow, Csaky, carboxylate)
#  c  Siderophore chemotype summary (assays + FTIR) and 16S rRNA identification
#  d  Maximum-likelihood 16S rRNA phylogeny of isolates S1-16 and S8-16 (MAFFT + IQ-TREE)
# Inputs: data/isolates_CAS_plate_screening.tsv (student report, docx table),
#         data/siderophore_assays_digitised.tsv (values digitised from the student's slides),
#         tables/isolates_16S_identification.tsv, data/isolates_phylogeny/iqtree.treefile
# =============================================================================
source("scripts/00_helpers.R")
suppressPackageStartupMessages(library(ape))
md20 <- read.delim(file.path(DIR_TAB, "Rhizosphere_sample_metadata.tsv"), check.names = FALSE)
loc_of <- setNames(LOCATION_LEVELS[match(md20$Location, LOCATION_LEVELS)], md20$Sample)
MICRO <- names(loc_of)                                   # all 19 microbiome samples

# ---- a: CAS plate screening -------------------------------------------------------------------------
cas <- read.delim(file.path(DIR_DATA, "isolates_CAS_plate_screening.tsv"))
cas <- cas[cas$Sample %in% MICRO, ]
cas$Location <- factor(loc_of[cas$Sample], levels = LOCATION_LEVELS)
cas$Grade <- factor(c("+", "++", "+++")[cas$CAS_halo_score], levels = c("+", "++", "+++"))
rec <- read.delim(file.path(DIR_DATA, "isolation_recovery_counts.tsv"))
rec <- rec[rec$Sample %in% MICRO, ]; rec$Total <- rec$Recovered_27C + rec$Recovered_4C
ca <- as.data.frame(table(Location = cas$Location, Grade = cas$Grade))
tot <- tapply(rec$Total, factor(loc_of[rec$Sample], levels = LOCATION_LEVELS), sum)
ca$Pct <- 100 * ca$Freq / tot[as.character(ca$Location)]
write.table(data.frame(Location = names(tot), Isolates_recovered = as.integer(tot),
                       CAS_positive = as.integer(table(cas$Location)[names(tot)]),
                       Pct_CAS_positive = round(100 * as.integer(table(cas$Location)[names(tot)]) / as.integer(tot), 1),
                       Strong_halo_pp_ppp = as.integer(tapply(cas$CAS_halo_score >= 2, cas$Location, sum)[names(tot)])),
            file.path(DIR_TAB, "isolates_CAS_screening_by_location.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
GRADE_COL <- c("+" = "#f6c99a", "++" = "#eb6834", "+++" = "#9c3510")      # one hue, light -> dark = halo size
pa <- ggplot(ca, aes(Location, Pct, fill = Grade)) +
  geom_col(width = 0.65, colour = "white", linewidth = 0.3) +
  geom_text(data = aggregate(cbind(Pct, Freq) ~ Location, ca, sum),
            aes(Location, Pct, label = paste0(Freq, "/", tot[as.character(Location)]), fill = NULL),
            vjust = -0.4, size = 2.3, family = FONT, colour = "grey20") +
  scale_fill_manual(values = GRADE_COL, name = "CAS halo") +
  scale_x_discrete(labels = SHORT_LOC2) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(x = NULL, y = "CAS-positive isolates (%)", title = "CAS-agar screening") +
  theme_pub(7.5) + theme(legend.position = c(0.85, 0.85), legend.key.size = unit(2.6, "mm"),
                         plot.title.position = "plot")

# ---- b: quantitative assays --------------------------------------------------------------------------
as <- read.delim(file.path(DIR_DATA, "siderophore_assays_digitised.tsv"))
as <- as[as$Isolate %in% c("S1-16", "S8-16"), ]
as_long <- do.call(rbind, lapply(c("Arnow_catecholate_OD", "Csaky_hydroxamate_OD", "CAS_shuttle_A630", "Carboxylate_OD"), function(v)
  data.frame(Isolate = as$Isolate, Assay = v, OD = as[[v]], Focal = as$In_16S_dataset)))
as_long$Assay <- factor(as_long$Assay, levels = c("Arnow_catecholate_OD", "Csaky_hydroxamate_OD", "CAS_shuttle_A630", "Carboxylate_OD"),
                        labels = c("Catecholate\n(Arnow, OD510)", "Hydroxamate\n(Csaky, OD530)", "CAS shuttle\n(A630; lower = more)", "Carboxylate\n(OD)"))
as_long$Isolate <- factor(as_long$Isolate, levels = c("S1-16", "S8-16"))
ISO_COL <- c("S1-16" = COL_LOCATION[[1]], "S8-16" = COL_LOCATION[[2]])
pb <- ggplot(as_long, aes(Isolate, OD, fill = Isolate)) +
  geom_col(width = 0.6) +
  geom_text(aes(label = sprintf("%.2f", OD)), vjust = -0.35, size = 2.1, family = FONT, colour = "grey25") +
  facet_wrap(~ Assay, nrow = 1, scales = "free_y") +
  scale_fill_manual(values = ISO_COL, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
  labs(x = NULL, y = "Absorbance", title = "Siderophore assays of selected isolates",
       subtitle = "S1-16 (Kings Bay, sample S1) and S8-16 (Gruvebadet, sample S8); single measurements") +
  theme_pub(7) + theme(axis.text.x = element_text(size = 6.3), strip.text = element_text(size = 6, face = "plain"),
                       plot.subtitle = element_text(size = 6, colour = "grey35"), plot.title.position = "plot")

# ---- c: chemotype + identification matrix ----------------------------------------------------------------
idt <- read.delim(file.path(DIR_TAB, "isolates_16S_identification.tsv"))
cas_score <- setNames(cas$CAS_halo_score, cas$Isolate)
mat <- data.frame(Isolate = c("S1-16", "S8-16"))
mat$Location <- LOCATION_LEVELS[1:2]
mat$Taxon <- idt$Assignment[match(mat$Isolate, idt$Isolate)]
mat$Identity <- sprintf("%.1f%%", idt$Identity_HQ_region_pct[match(mat$Isolate, idt$Isolate)])
mat$CAS_plate <- ifelse(is.na(cas_score[mat$Isolate]), "n.r.", strrep("+", cas_score[mat$Isolate]))
lev <- function(x, hi, mid) ifelse(is.na(x), "n.d.", ifelse(x >= hi, "High", ifelse(x >= mid, "Moderate", "Low")))
mat$Catecholate <- lev(as$Arnow_catecholate_OD[match(mat$Isolate, as$Isolate)], 2, 1)
mat$Hydroxamate <- lev(as$Csaky_hydroxamate_OD[match(mat$Isolate, as$Isolate)], 1, 0.3)
mat$FTIR <- as$FTIR_functional_groups[match(mat$Isolate, as$Isolate)]; mat$FTIR[is.na(mat$FTIR)] <- "n.d."
mat$FTIR <- sub(" \\(.*", "", sub("Carboxylate dominant \\+ aromatic", "Carboxylate\n+ aromatic", mat$FTIR))
cols <- c("Taxon", "Identity", "CAS_plate", "Catecholate", "Hydroxamate", "FTIR")
ml <- do.call(rbind, lapply(cols, function(cn) data.frame(Isolate = mat$Isolate, Col = cn, Val = mat[[cn]])))
ml$Col <- factor(ml$Col, levels = cols, labels = c("16S rRNA\nassignment", "Identity\n(HQ region)", "CAS agar\nhalo", "Catechol-\nate\n(Arnow)", "Hydroxa-\nmate\n(Csaky)", "FTIR\ngroups"))
ml$Isolate <- factor(ml$Isolate, levels = rev(mat$Isolate))
ml$Fill <- ifelse(ml$Val == "High", "#eb6834", ifelse(ml$Val == "Moderate", "#f6c99a", ifelse(ml$Val %in% c("Low"), "#efeee9", "white")))
ml$Face <- ifelse(as.integer(ml$Col) == 1, "italic", "plain")
pc <- ggplot(ml, aes(Col, Isolate)) +
  geom_tile(aes(fill = Fill), colour = "grey80", linewidth = 0.3) +
  geom_text(aes(label = sub(" sp\\.", "\nsp.", Val), fontface = Face), size = 2.1, family = FONT, colour = "grey15", lineheight = 0.85) +
  scale_fill_identity() + scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL, title = "Isolate chemotype and identity",
       caption = "n.r. = not recorded in the CAS-agar screen; identity over the high-quality read region") +
  theme_minimal(base_size = 7, base_family = FONT) +
  theme(panel.grid = element_blank(), axis.text.x.top = element_text(size = 6, colour = "grey20"),
        axis.text.y = element_text(face = "bold", colour = c(COL_LOCATION[[2]], COL_LOCATION[[1]])),
        plot.title = element_text(face = "bold", size = 8), plot.title.position = "plot",
        plot.caption = element_text(size = 5.5, colour = "grey40", hjust = 0))

# ---- d: ML phylogeny ---------------------------------------------------------------------------------------
tr <- read.tree(file.path(DIR_DATA, "isolates_phylogeny", "iqtree.treefile"))
MODEL <- sub(".*BIC: ", "", grep("Best-fit model", readLines(file.path(DIR_DATA, "isolates_phylogeny", "iqtree.iqtree")), value = TRUE)[1])
tr <- ladderize(phangorn::midpoint(tr))
refs <- read.delim(file.path(DIR_DATA, "isolates_phylogeny", "reference_selection.tsv"))
lab_of <- function(t) {
  if (grepl("^ISO_", t)) return(sub("^ISO_", "", t))
  o <- refs$Organism[match(t, refs$Accession)]
  paste0(paste(strsplit(o, " ")[[1]][1:2], collapse = " "), " (", t, ")")
}
pdf(NULL); plot.phylo(tr, plot = FALSE); lp <- get("last_plot.phylo", envir = .PlotPhyloEnv); dev.off()
xx <- lp$xx; yy <- lp$yy; nt <- Ntip(tr); e <- tr$edge
seg_h <- data.frame(x = xx[e[, 1]], xend = xx[e[, 2]], y = yy[e[, 2]])
seg_v <- do.call(rbind, lapply(unique(e[, 1]), function(n) { ch <- e[e[, 1] == n, 2]; data.frame(x = xx[n], y = min(yy[ch]), yend = max(yy[ch])) }))
tips <- data.frame(t = tr$tip.label, x = xx[1:nt], y = yy[1:nt])
tips$lab <- sapply(tips$t, lab_of); tips$iso <- grepl("^ISO_", tips$t)
tips$phy <- sapply(tips$t, function(t) {
  if (t == "ISO_S1-16") return("Actinomycetota"); if (t == "ISO_S8-16") return("Bacillota")
  g <- refs$GTDB_taxonomy[match(t, refs$Accession)]
  if (grepl("Actinomycetota", g)) "Actinomycetota" else "Bacillota" })
sup <- data.frame(node = (nt + 1):(nt + tr$Nnode), lab = tr$node.label)
sup$ufb <- suppressWarnings(as.numeric(sub(".*/", "", sup$lab)))
sup$alrt <- suppressWarnings(as.numeric(sub("/.*", "", sup$lab)))
sup$x <- xx[sup$node]; sup$y <- yy[sup$node]
sup <- sup[!is.na(sup$ufb) & sup$ufb >= 70, ]
PHY_COL <- c(Actinomycetota = PAL8[7], Bacillota = PAL8[6])
xmax <- max(xx)
tip_expr <- sapply(seq_len(nt), function(i) {
  if (tips$iso[i]) return(paste0('bold("', tips$lab[i], '")'))
  sp <- sub(" \\(.*", "", tips$lab[i]); acc <- sub(".*\\(", "(", tips$lab[i])
  if (grepl(" sp\\.$", sp)) paste0('italic("', sub(" sp\\.$", "", sp), '")~plain("sp. ', acc, '")')
  else paste0('italic("', sp, '")~plain("', acc, '")')
})
pd <- ggplot() +
  geom_segment(data = seg_h, aes(x, y, xend = xend, yend = y), linewidth = 0.3, colour = "grey30") +
  geom_segment(data = seg_v, aes(x, y, xend = x, yend = yend), linewidth = 0.3, colour = "grey30") +
  geom_point(data = sup, aes(x, y, fill = ufb >= 95), shape = 21, size = 1.3, stroke = 0.2, colour = "grey20") +
  geom_point(data = tips, aes(x, y, colour = phy, size = iso)) +
  geom_text(data = tips, aes(x + xmax * 0.015, y, label = tip_expr, colour = ifelse(iso, "iso", phy)), parse = TRUE,
            hjust = 0, size = 1.95, family = FONT, show.legend = FALSE) +
  scale_colour_manual(values = c(PHY_COL, iso = "#111111"), breaks = names(PHY_COL), name = NULL) +
  scale_size_manual(values = c(`FALSE` = 0.8, `TRUE` = 2.2), guide = "none") +
  scale_fill_manual(values = c(`TRUE` = "grey20", `FALSE` = "white"), labels = c(`TRUE` = "UFBoot >= 95", `FALSE` = "UFBoot 70-94"), name = NULL) +
  annotate("segment", x = 0, xend = 0.05, y = 0.2, yend = 0.2, linewidth = 0.4) +
  annotate("text", x = 0.025, y = -0.5, label = "0.05", size = 2, family = FONT) +
  scale_x_continuous(limits = c(0, xmax * 2.05), expand = c(0, 0)) +
  scale_y_continuous(expand = expansion(add = c(1.2, 0.8))) +
  labs(title = paste0("16S rRNA gene ML phylogeny (IQ-TREE, ", MODEL, ")")) +
  theme_void(base_family = FONT) +
  theme(plot.title = element_text(face = "bold", size = 8), legend.position = "bottom", legend.text = element_text(size = 6),
        legend.key.size = unit(2.5, "mm"), legend.box = "vertical", legend.spacing.y = unit(0, "mm"))

pc2 <- pc / plot_spacer() + plot_layout(heights = c(1, 1.1))
p <- ((pa | pb) + plot_layout(widths = c(0.85, 1.9))) / ((pc2 | pd) + plot_layout(widths = c(1, 1.3))) + plot_layout(heights = c(1, 1.35)) +
  plot_annotation(tag_levels = "a", theme = theme(plot.tag = element_text(family = FONT, face = "bold", size = 10))) &
  theme(plot.tag = element_text(family = FONT, face = "bold", size = 10))
save_fig(p, "Fig6_isolates_siderophore_phylogeny", 183, 185)
