#!/usr/bin/env bash
# PICRUSt2 v2.6.3 commands used for this project (run from a PICRUSt2 environment).
# The full 20,000-genome prokaryotic reference needed > 6 GB RAM in EPA-ng, so the reference
# was pruned to the 30 nearest genomes of every ASV (vsearch) + 1,500 random genomes (5,690 tips; nearest genomes of the 20-sample ASVs merged with the earlier selection).
set -euo pipefail
REF=$(python -c "import picrust2,os;print(os.path.dirname(picrust2.__file__))")/default_files/prokaryotic
mkdir -p pruned out
# 1. nearest references per ASV
awk '/^>/{print;next}{gsub(/[-.]/,"");print}' $REF/pro_ref/pro_ref.fna > pruned/ref_degap.fna
vsearch --usearch_global asv.fna --db pruned/ref_degap.fna --id 0.70 --maxaccepts 30 --maxrejects 300 --blast6out pruned/hits.tsv
awk '{print $2}' pruned/hits.tsv | sort -u > pruned/keep_hits.txt
grep ">" $REF/pro_ref/pro_ref.fna | sed 's/>//' | shuf --random-source=<(yes) -n 1500 > pruned/keep_random.txt
cat pruned/keep_hits.txt pruned/keep_random.txt | sort -u > pruned/keep.txt
# 2. pruned tree / alignment / HMM (tree pruned with ape::keep.tip in R)
mkdir -p pruned/pro_ref
Rscript -e 'library(ape); t<-read.tree("'$REF'/pro_ref/pro_ref.tre"); k<-intersect(readLines("pruned/keep.txt"),t$tip.label); write.tree(keep.tip(t,k),"pruned/pro_ref/pro_ref.tre")'
awk 'NR==FNR{k[$1]=1;next} /^>/{p=(substr($1,2) in k)} p' pruned/keep.txt $REF/pro_ref/pro_ref.fna > pruned/pro_ref/pro_ref.fna
cp $REF/pro_ref/pro_ref.model $REF/pro_ref/pro_ref.raxml_info pruned/pro_ref/
hmmbuild --dna --informat afa pruned/pro_ref/pro_ref.hmm pruned/pro_ref/pro_ref.fna
for t in 16S ko ec; do zcat $REF/$t.txt.gz | awk -F'\t' 'NR==FNR{k[$1]=1;next} FNR==1 || ($1 in k)' pruned/keep.txt - | gzip > pruned/${t}_sub.txt.gz; done
# (KO/EC columns that are constant across the 5,472 genomes were dropped before hsp.py; all were zero)
# 3. placement and hidden-state prediction
place_seqs.py -s asv.fna -o out/placed.tre -p 2 -r pruned/pro_ref --intermediate out/place_tmp
hsp.py -t out/placed.tre -o out/marker_nsti_predicted.tsv.gz --observed_trait_table pruned/16S_sub.txt.gz -db oldIMG -n -p 2
hsp.py -t out/placed.tre -o out/KO_predicted_var.tsv.gz --observed_trait_table pruned/ko_var.txt.gz -db oldIMG -p 1
hsp.py -t out/placed.tre -o out/EC_predicted_var.tsv.gz --observed_trait_table pruned/ec_var.txt.gz -db oldIMG -p 1
# 4. metagenome and pathway predictions
for t in KO EC; do metagenome_pipeline.py -i counts.tsv -m out/marker_nsti_predicted.tsv.gz -f out/${t}_predicted_var.tsv.gz -o out/${t}_metagenome_out --strat_out --max_nsti 2; done
pathway_pipeline.py -i out/EC_metagenome_out/pred_metagenome_unstrat.tsv.gz -o out/pathways_out -p 2 -db oldIMG
