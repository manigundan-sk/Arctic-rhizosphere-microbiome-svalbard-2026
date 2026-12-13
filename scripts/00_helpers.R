# =============================================================================
# 00_helpers.R — shared settings for the Arctic rhizosphere (Svalbard 2023) analysis — 19 rhizosphere samples, 4 locations (S9 excluded)
# Sourced by every figure script. Run all scripts from the project root:
#   setwd("Arctic_rhizosphere_19samples")
# =============================================================================
invisible(suppressWarnings(Sys.setlocale("LC_CTYPE", "C.UTF-8")))  # unicode glyphs (R², –)
suppressPackageStartupMessages({
  library(phyloseq); library(vegan); library(ggplot2); library(patchwork)
  library(ggrepel); library(ragg); library(svglite)
})

# ---- Paths ------------------------------------------------------------------
DIR_DATA <- "data"; DIR_TAB <- "tables"; DIR_FIG <- "figures"
PS_RHIZO <- file.path(DIR_DATA, "ps_rhizosphere_19samples.rds")

# ---- Grouping (metadata: 4 sampling locations, 19 samples) ------------------
LOCATION_LEVELS <- c("Kings Bay (Ny-\u00c5lesund)", "Gruvebadet Atmospheric Lab", "Airport (Hamnerabben)", "Coal Mining Area")
SHORT_LOC  <- setNames(c("Kings Bay", "Gruvebadet", "Airport", "Coal mining"), LOCATION_LEVELS)          # one line
SHORT_LOC2 <- setNames(c("Kings\nBay", "Gruve-\nbadet", "Airport", "Coal\nmining"), LOCATION_LEVELS)    # two lines

# ---- Colour: fixed-order categorical palette (CVD-validated, 8 slots) --------
PAL8  <- c("#2a78d6", "#eb6834", "#1baf7a", "#eda100",
           "#e87ba4", "#008300", "#4a3aa7", "#e34948")
GREY_OTHER <- "#b9b8b0"
COL_LOCATION <- setNames(PAL8[1:4], LOCATION_LEVELS)
SHP_LOCATION <- setNames(c(21, 22, 24, 23), LOCATION_LEVELS)   # shape = secondary encoding

# ---- Theme (journal style, Arial) --------------------------------------------
FONT <- "Arial"
theme_pub <- function(base = 9) {
  theme_classic(base_size = base, base_family = FONT) +
    theme(axis.line = element_line(linewidth = 0.35, colour = "grey25"),
          axis.ticks = element_line(linewidth = 0.35, colour = "grey25"),
          axis.text = element_text(colour = "grey15"),
          strip.background = element_blank(),
          strip.text = element_text(face = "bold"),
          legend.key.size = unit(3.2, "mm"),
          legend.text = element_text(hjust = 0),
          plot.title = element_text(face = "bold", size = base + 1),
          plot.tag = element_text(face = "bold", size = base + 3))
}

# ---- Italic taxon labels (plotmath) -------------------------------------------
# Genus names italic; "Candidatus X" -> Ca. italic(X); uncultured clade codes
# (e.g. RB41, 67-14, KD4-96) stay roman; "Others"/"Unclassified" roman.
taxon_label <- function(x) {
  sapply(x, function(z) {
    if (grepl(" \\(", z)) {                                   # "Genus (Family)" -> italic genus + plain suffix
      main <- sub(" \\(.*", "", z); suf <- sub("^[^(]*", "", z)
      return(paste0(taxon_label(main), '~plain("', suf, '")'))
    }
    if (grepl("^Unclassified ", z)) return(paste0('plain("', z, '")'))
    q <- function(s) paste0('"', gsub('"', "", s), '"')
    if (z %in% c("Others", "Unclassified", "Other"))      return(paste0("plain(", q(z), ")"))
    if (grepl("^Candidatus ", z))
      return(paste0('plain("Ca.")~italic(', q(sub("^Candidatus ", "", z)), ")"))
    if (grepl("^[A-Z][a-z]+ sensu stricto", z)) {
      g <- sub(" .*", "", z); rest <- sub("^[A-Za-z]+ ", "", z)
      return(paste0("italic(", q(g), ")~plain(", q(rest), ")"))
    }
    if (grepl("^[A-Z][a-z]+(-[A-Z][a-z]+)*$", z)) return(paste0("italic(", q(z), ")"))
    paste0("plain(", q(z), ")")
  }, USE.NAMES = FALSE)
}
italic_labeller <- function(x) parse(text = taxon_label(x))

# ---- Save JPEG (600 dpi) + editable SVG ---------------------------------------
save_fig <- function(p, name, w, h) {
  ggsave(file.path(DIR_FIG, paste0(name, ".jpg")), p, width = w, height = h,
         units = "mm", dpi = 600, device = ragg::agg_jpeg, quality = 100)
  ggsave(file.path(DIR_FIG, paste0(name, ".svg")), p, width = w, height = h,
         units = "mm", device = svglite::svglite,
         system_fonts = list(sans = FONT))
  message("Saved ", name, " (.jpg + .svg)")
}

fmt_p <- function(p) ifelse(p < 0.001, "< 0.001", formatC(p, format = "f", digits = 3))

# ---- Load the cleaned 20-sample object with grouping factors in fixed order ----
load_ps <- function() {
  ps <- readRDS(PS_RHIZO)
  sd <- data.frame(sample_data(ps), check.names = FALSE)
  sd$Location    <- factor(as.character(sd$Location), levels = LOCATION_LEVELS)
  sample_data(ps) <- sample_data(sd)
  ps
}

# ---- Genus-level feature table --------------------------------------------------
# Unassigned genera are named after the lowest assigned rank ("Unclassified Xanthobacteraceae"),
# so that they are not lumped into one artificial "Un_classified" genus.
genus_label <- function(tax) {
  ranks <- c("Phylum", "Class", "Order", "Family", "Genus")
  apply(tax[, ranks], 1, function(r) {
    ok <- !is.na(r) & r != "Un_classified" & r != ""
    if (ok[5]) return(unname(r[5]))
    if (!any(ok)) return("Unclassified Bacteria")
    paste("Unclassified", unname(r[max(which(ok))]))
  })
}
genus_table <- function(ps) {
  cnt <- as(otu_table(ps), "matrix"); if (!taxa_are_rows(ps)) cnt <- t(cnt)
  tax <- as.data.frame(tax_table(ps), stringsAsFactors = FALSE)
  lab <- genus_label(tax)
  # disambiguate identical genus names from different families (e.g. "uncultured")
  key <- paste(lab, tax$Family, sep = "||")
  m <- rowsum(cnt, key)
  info <- unique(data.frame(key = key, Genus_label = lab, tax[, c("Phylum", "Class", "Order", "Family")],
                            stringsAsFactors = FALSE))
  info <- info[match(rownames(m), info$key), ]
  dup <- duplicated(info$Genus_label) | duplicated(info$Genus_label, fromLast = TRUE)
  info$Feature <- ifelse(dup, paste0(info$Genus_label, " (", info$Family, ")"), info$Genus_label)
  rownames(m) <- info$Feature; rownames(info) <- info$Feature
  list(counts = m, info = info[, c("Feature", "Phylum", "Class", "Order", "Family", "Genus_label")])
}

# ---- sample sizes per location as text, e.g. "5, 4, 6, 5" ----------------------
n_str <- function(sd) paste(as.integer(table(factor(sd$Location, levels = LOCATION_LEVELS))), collapse = ", ")
# "p = 0.012" or "p < 0.001"
p_eq <- function(p, sym = "p") ifelse(p < 0.001, paste(sym, "< 0.001"), paste(sym, "=", formatC(p, format = "f", digits = 3)))
