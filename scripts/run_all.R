# Reproduce all figures and tables from the project root:  Rscript scripts/run_all.R
# R (>= 4.3): phyloseq, Biostrings, DESeq2, ALDEx2 (Bioconductor); vegan, ggplot2, patchwork, ggrepel, ragg,
#   svglite, openxlsx, randomForest, ape, phangorn, sf, terra (CRAN); LinDA (github: zhouhj1994/LinDA)
# External: mafft 7.505, FastTree 2.1.11, IQ-TREE 2.0.7, vsearch 2.27, GMT 6.5 + GSHHG 2.3.7, LEfSe 1.1.2 (python)
# Run separately before 09 and 12: scripts/picrust2_commands.sh, scripts/12a/12b (python), scripts/12c_iqtree_commands.sh
steps <- c("01_prepare_rhizosphere_data.R", "02_rarefaction_curve.R", "03_alpha_diversity.R", "04_beta_diversity.R",
           "05_relative_abundance.R", "06_core_microbiome.R", "07_differential_abundance.R", "08_phylogeny.R",
           "09_picrust2_siderophore.R", "10_isolates.R", "11_map_Fig1.R", "13_Fig2_diversity_composition.R",
           "12_Fig6_isolates_siderophore_phylogeny.R")
for (f in steps) { message("== ", f); source(file.path("scripts", f), local = new.env()) }
system("python3 scripts/14_supplementary_tables.py")
