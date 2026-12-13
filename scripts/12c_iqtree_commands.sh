#!/usr/bin/env bash
# Isolate 16S phylogeny: MAFFT v7.505 + IQ-TREE 2.0.7 (ModelFinder, 1,000 UFBoot, 1,000 SH-aLRT)
cd data/isolates_phylogeny
mafft --auto --thread 2 --quiet isolates_and_references.fasta > aln_mafft.fasta
python3 ../../scripts/12d_trim_alignment.py aln_mafft.fasta aln_trimmed.fasta   # region shared by both isolate contigs, columns >= 50% non-gap
iqtree2 -s aln_trimmed.fasta -m MFP -B 1000 -alrt 1000 -T 2 --seed 123 --prefix iqtree
