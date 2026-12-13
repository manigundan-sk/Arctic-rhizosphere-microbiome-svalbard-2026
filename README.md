# Human footprint and habitat shape the rhizosphere microbiome and siderophore-mediated iron acquisition of High-Arctic tundra plants at Ny-Ålesund, Svalbard

Data and analysis code for the manuscript of the same title (submitted to *Rhizosphere*).

Rhizosphere soils of 12 vascular plant species were collected at 19 sites in four habitats around Ny-Ålesund,
Svalbard (78.9° N) during the Indian Arctic Scientific Expedition 2023: Kings Bay research settlement (n = 4),
Gruvebadet Atmospheric Laboratory (n = 4), Hamnerabben airport ridge (n = 6) and an abandoned coal-mining area (n = 5).
The study combines 16S rRNA gene (V3–V4) amplicon sequencing, PICRUSt2 prediction of 52 siderophore-related genes
and cultivation of 1,099 bacterial isolates screened for siderophore production.

## Raw data
Raw reads: NCBI SRA, BioProject **PRJNA1577632** (BioSamples SAMN66164866–SAMN66164884).
Sample S9 (*Silene wahlbergella*) was excluded from all analyses because it was not collected at the intended
location (`EXCLUDE` in `scripts/01_prepare_rhizosphere_data.R`).

## Repository layout
```
data/           DADA2 ASV tables (data/new_asv/), sample metadata, PICRUSt2 outputs, coastline masks,
                isolate records, Sanger reads and isolate phylogeny files
scripts/        one script per analysis or figure (run from the repository root)
tables/         all result tables (tab-separated) and the ASV workbook
figures/        editable SVG versions of all figures
supplementary/  Supplementary Tables S1–S9 and Supplementary Data 1–2
```

## Figures and scripts
| Figure | Script |
|---|---|
| Fig. 1 Study area map | `11_map_Fig1.R` |
| Fig. 2 Diversity and composition | `03`, `04`, `05` → `13_Fig2_diversity_composition.R` |
| Fig. 3 Core microbiome | `06_core_microbiome.R` |
| Fig. 4 Habitat-discriminant genera (RF, DESeq2, LEfSe, ALDEx2, LinDA) | `07_differential_abundance.R` |
| Fig. 5 PICRUSt2 siderophore genes | `picrust2_commands.sh` → `09_picrust2_siderophore.R` |
| Fig. 6 Siderophore-producing isolates and 16S rRNA gene phylogeny | `12a`–`12d`, `12c_iqtree_commands.sh` → `12_Fig6_isolates_siderophore_phylogeny.R` |
| Figs. S1–S7 | `02`, `03`, `04`, `08`, `05`, `08`, `10` |
| Tables S1–S9 | `14_supplementary_tables.py` |

Run everything (except the PICRUSt2 and IQ-TREE shell steps) with:
```
Rscript scripts/run_all.R
```

## Software
R 4.3 (phyloseq, vegan, DESeq2, ALDEx2, LinDA, randomForest, ape, phangorn, sf, ggplot2, patchwork);
PICRUSt2 2.6.3 (EPA-ng 0.3.8, gappa 0.9, castor); MAFFT 7.505; FastTree 2.1.11; IQ-TREE 2.0.7; VSEARCH 2.27;
LEfSe 1.1.2; GMT 6.5 with GSHHG 2.3.7.

## Notes
- PICRUSt2: the full prokaryotic reference exceeded the available memory in EPA-ng, so the reference tree was
  pruned to 5,690 genomes (30 nearest references per ASV plus 1,500 random genomes). Weighted NSTI 0.08–0.17.
- Library sizes range from 995 (S25) to 43,447 reads. Alpha diversity is rarefied to the smallest library;
  `tables/alpha_diversity_sensitivity_depth.tsv` repeats the tests at 3,282 and 6,288 reads.

## Citation
If you use this code or data, please cite the article (citation to be added on publication) and the Zenodo archive
of this repository (DOI badge above, once released).

## Licence
Code: MIT licence (see `LICENSE`). Data and tables: CC BY 4.0.
