# =============================================================================
# 01_prepare_rhizosphere_data.R  (19 rhizosphere samples, 4 locations; S9 excluded)
# Build the phyloseq object from the DADA2 ASV tables (data/new_asv/) and the sample
# metadata (data/Metadata_20samples.xlsx), remove organelle ASVs and ASVs absent from
# these samples, and export ASV taxonomy, ASV counts and ASV sequences.
# Output: data/ps_rhizosphere_19samples.rds, tables/*
# =============================================================================
source("scripts/00_helpers.R")
suppressPackageStartupMessages({ library(openxlsx); library(Biostrings) })

ab  <- read.delim(file.path(DIR_DATA, "new_asv", "ASV_abundance.txt"), row.names = 1, check.names = FALSE)
tx  <- read.delim(file.path(DIR_DATA, "new_asv", "ASV_taxonomy.txt"), row.names = 1, check.names = FALSE)
sq  <- readDNAStringSet(file.path(DIR_DATA, "new_asv", "ASV_sequences.fasta"))
tx[tx == "Un_classified" | tx == ""] <- NA                              # unify missing ranks
stopifnot(identical(sort(rownames(ab)), sort(rownames(tx))), all(rownames(ab) %in% names(sq)))
ps_all <- phyloseq(otu_table(as.matrix(ab), taxa_are_rows = TRUE),
                   tax_table(as.matrix(tx[rownames(ab), ])), refseq(sq[rownames(ab)]))

# ---- 1. Metadata ---------------------------------------------------------------------------
md <- read.xlsx(file.path(DIR_DATA, "Metadata_20samples.xlsx"), sheet = 1,
                check.names = FALSE, sep.names = " ")
md$Sample <- sub("^S0", "S", md$`Sample ID`)
EXCLUDE <- "S9"                                                   # not collected at the intended location (user decision)
md <- md[!md$Sample %in% EXCLUDE, ]
md$Plant_species <- sub("Oxyria digina", "Oxyria digyna", md$`Plant Name`)
md$Location <- ifelse(grepl("Kingsbay", md$Place, ignore.case = TRUE), LOCATION_LEVELS[1],
               ifelse(grepl("Gruvebadet", md$Place, ignore.case = TRUE), LOCATION_LEVELS[2],
               ifelse(grepl("Airport", md$Place, ignore.case = TRUE), LOCATION_LEVELS[3],
               ifelse(grepl("Coal", md$Place, ignore.case = TRUE), LOCATION_LEVELS[4], NA))))
stopifnot(!anyNA(md$Location), all(md$Sample %in% sample_names(ps_all)))

sd <- data.frame(Sample = md$Sample, Sample_ID = md$`Sample ID`, Sample_Name = md$`Sample Name`,
                 Place = md$Place, Location = factor(md$Location, levels = LOCATION_LEVELS),
                 Ecosystem = md$Ecosystem, Sample_type = md$`Sample type`,
                 Plant_species = md$Plant_species, Plant_genus = sub(" .*", "", md$Plant_species),
                 Latitude = md$Latitude, Longitude = md$Longitude, row.names = md$Sample)

# ---- 2. Subset + clean-up ------------------------------------------------------------------
ps <- prune_samples(sd$Sample, ps_all)
sample_data(ps) <- sample_data(sd)
tt <- as.data.frame(tax_table(ps), stringsAsFactors = FALSE)
drop <- is.na(tt$Kingdom) | tt$Kingdom %in% c("Eukaryota", "Unassigned") |
        tt$Order %in% "Chloroplast" | tt$Family %in% "Mitochondria"
tax_table(ps)[is.na(tax_table(ps))] <- "Un_classified"                      # keep downstream convention
n_start <- ntaxa(ps)
ps <- prune_taxa(!drop, ps)
ps <- prune_taxa(taxa_sums(ps) > 0, ps)
message(nsamples(ps), " samples; ASVs ", n_start, " -> ", ntaxa(ps),
        " (", sum(drop), " mitochondria/chloroplast removed; rest absent from these samples)")

seqs <- refseq(ps)
rc <- grepl("TTACCGC.GCTGCTGGCAC", as.character(seqs))             # re-orient reverse-complemented ASVs
if (any(rc)) seqs[rc] <- reverseComplement(seqs[rc])

# ---- 3. Rename ASVs by abundance --------------------------------------------------------------
ord <- order(-taxa_sums(ps))
ps <- prune_taxa(taxa_names(ps)[ord], ps)
ids <- sprintf("ASV%04d", seq_len(ntaxa(ps)))
seq_chr <- as.character(seqs[taxa_names(ps)])
seqs_out <- DNAStringSet(setNames(seq_chr, ids))
taxa_names(ps) <- ids
ps <- phyloseq(otu_table(ps), tax_table(ps), sample_data(ps), refseq(seqs_out))
saveRDS(ps, PS_RHIZO)

# ---- 4. Export --------------------------------------------------------------------------------
num <- function(x) as.numeric(sub("\\D+", "", x))
s_ord <- rownames(sd)[order(sd$Location, num(rownames(sd)))]
cnt <- as(otu_table(ps), "matrix"); if (!taxa_are_rows(ps)) cnt <- t(cnt)
cnt <- cnt[, s_ord]
tax <- as.data.frame(tax_table(ps), stringsAsFactors = FALSE)
taxonomy <- data.frame(ASV_ID = ids, tax, Length_bp = nchar(seq_chr), Total_reads = rowSums(cnt),
                       Prevalence = rowSums(cnt > 0), Sequence = seq_chr, check.names = FALSE)
counts <- data.frame(ASV_ID = ids, cnt, check.names = FALSE)
meta_out <- data.frame(sd[s_ord, ], Reads = colSums(cnt), Observed_ASVs = colSums(cnt > 0), check.names = FALSE)

write.table(taxonomy, file.path(DIR_TAB, "Rhizosphere_ASV_taxonomy.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(counts,   file.path(DIR_TAB, "Rhizosphere_ASV_counts.tsv"),   sep = "\t", quote = FALSE, row.names = FALSE)
write.table(meta_out, file.path(DIR_TAB, "Rhizosphere_sample_metadata.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
writeXStringSet(seqs_out, file.path(DIR_TAB, "Rhizosphere_ASV_sequences.fasta"))

wb <- createWorkbook(); modifyBaseFont(wb, fontName = "Arial", fontSize = 10)
hs <- createStyle(fontColour = "#FFFFFF", fgFill = "#1F4E78", textDecoration = "bold", wrapText = TRUE)
add <- function(name, df, widths = NULL) {
  addWorksheet(wb, name); writeData(wb, name, df, headerStyle = hs)
  freezePane(wb, name, firstRow = TRUE, firstCol = TRUE)
  if (!is.null(widths)) setColWidths(wb, name, seq_along(widths), widths)
}
add("README", data.frame(Notes = c(
  "Arctic rhizosphere 16S rRNA ASV tables — Ny-Ålesund, Svalbard (Indian Arctic Expedition 2023) — 20 samples",
  paste0("Samples (", ncol(cnt), "): ", paste(colnames(cnt), collapse = ", "), "."),
  paste0("Locations: ", paste(sapply(LOCATION_LEVELS, function(l) paste0(l, " (", paste(rownames(sd)[sd$Location == l], collapse = ", "), ")")), collapse = "; "), "."),
  "Removed: mitochondria/chloroplast ASVs and ASVs with 0 reads in these 19 samples. Sample S9 (Silene wahlbergella) was excluded because it was not collected at the intended location.",
  paste0("Result: ", ntaxa(ps), " bacterial ASVs; ", format(sum(cnt), big.mark = ","), " reads; ",
         format(min(colSums(cnt)), big.mark = ","), "–", format(max(colSums(cnt)), big.mark = ","), " reads per sample."),
  "ASV IDs renumbered by total reads (ASV0001 = most abundant). Counts are raw (not rarefied).",
  "'Oxyria digina' corrected to Oxyria digyna. Sequences contain a 10-N spacer (DADA2 concatenated, non-overlapping reads).")), 160)
add("Sample_metadata", meta_out)
add("ASV_taxonomy", taxonomy, c(10, 10, 18, 20, 22, 24, 26, 10, 11, 11, 60))
add("ASV_counts", counts)
comb <- data.frame(taxonomy[, c("ASV_ID", colnames(tax))], cnt, check.names = FALSE)
add("ASV_table_with_taxonomy", comb, c(10, 10, 18, 20, 22, 24, 26))
first <- ncol(comb) - ncol(cnt) + 1; lastc <- ncol(comb)
writeData(wb, "ASV_table_with_taxonomy", "Total_reads", startCol = lastc + 1)
addStyle(wb, "ASV_table_with_taxonomy", hs, rows = 1, cols = lastc + 1)
writeFormula(wb, "ASV_table_with_taxonomy",
             paste0("SUM(", int2col(first), 2:(nrow(comb) + 1), ":", int2col(lastc), 2:(nrow(comb) + 1), ")"),
             startCol = lastc + 1, startRow = 2)
saveWorkbook(wb, file.path(DIR_TAB, "Arctic_rhizosphere_19samples_ASV_tables.xlsx"), overwrite = TRUE)
