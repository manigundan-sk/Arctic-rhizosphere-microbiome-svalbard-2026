#!/usr/bin/env python3
"""14_supplementary_tables.py — assemble Supplementary Tables S1–S9 (xlsx) from tables/*.tsv.
Run from the project root after all R scripts:  python3 scripts/14_supplementary_tables.py"""
import csv, os
import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment

T = 'tables'
D = 'data'
SHEETS = [
    ('S1_Samples', 'Supplementary Table 1 | Rhizosphere samples (n = 19), host plants, locations, coordinates and sequencing depth.',
     ['Rhizosphere_sample_metadata.tsv']),
    ('S2_Alpha', 'Supplementary Table 2 | Alpha diversity per sample (rarefied to the smallest library), Kruskal–Wallis and pairwise Wilcoxon tests, and sensitivity to rarefaction depth.',
     ['alpha_diversity_per_sample.tsv', 'alpha_diversity_kruskal_wallis.tsv', 'alpha_diversity_pairwise_wilcoxon.tsv', 'alpha_diversity_sensitivity_depth.tsv']),
    ('S3_Beta', 'Supplementary Table 3 | PERMANOVA and dispersion tests (Bray–Curtis, Jaccard, UniFrac) and pairwise PERMANOVA.',
     ['beta_diversity_permanova.tsv', 'beta_diversity_pairwise_permanova.tsv', 'unifrac_permanova.tsv']),
    ('S4_Composition', 'Supplementary Table 4 | Mean relative abundance (%) of phyla and genera per location and Kruskal–Wallis tests.',
     ['relative_abundance_phylum_mean_by_location.tsv', 'relative_abundance_genus_mean_by_location.tsv', 'relative_abundance_kruskal_wallis.tsv']),
    ('S5_Core', 'Supplementary Table 5 | Core microbiome summary, sensitivity to the prevalence threshold, reads in core per sample, core genera and core ASVs (>= 0.01% in >= 75% of a location\'s samples).',
     ['core_summary.tsv', 'core_sensitivity_prevalence.tsv', 'core_share_per_sample.tsv', 'core_genera_by_location.tsv', 'core_ASVs_by_location.tsv']),
    ('S6_DiffAbund', 'Supplementary Table 6 | Location-discriminant genera: consensus markers, method counts, random forest (importance and confusion matrix), DESeq2, LEfSe, ALDEx2, LinDA and depleted taxa.',
     ['DA_consensus_markers.tsv', 'DA_method_counts.tsv', 'DA_random_forest_confusion.tsv', 'DA_random_forest.tsv', 'DA_DESeq2_one_vs_rest.tsv',
      'DA_LEfSe_all_levels.tsv', 'DA_ALDEx2_one_vs_rest.tsv', 'DA_LinDA_one_vs_rest.tsv', 'DA_depleted_one_vs_rest.tsv']),
    ('S7_Siderophore_KOs', 'Supplementary Table 7 | PICRUSt2 siderophore KEGG orthologs (CPM per sample), gene-group tests, contributing genera, MetaCyc pathways and functional PERMANOVA.',
     ['picrust2_siderophore_categories.tsv', 'picrust2_siderophore_categories_per_sample.tsv', 'picrust2_siderophore_KOs.tsv',
      'picrust2_siderophore_biosynthesis_contributors.tsv', 'picrust2_metacyc_siderophore_pathways.tsv', 'picrust2_functional_permanova.tsv']),
    ('S8_Isolates', 'Supplementary Table 8 | Isolates recovered at 4 °C and 27 °C per sample and location, morphology and pigment tests, and CAS-agar screening (19 rhizosphere samples).',
     ['isolates_per_sample.tsv', 'isolates_per_location.tsv', 'isolates_trait_tests.tsv', 'isolates_CAS_screening_by_location.tsv']),
    ('S9_Isolate_ID', 'Supplementary Table 9 | Siderophore assays (single values), 16S rRNA gene identification of isolates S1-16 and S8-16, and reference genomes used in the phylogeny (Fig. 6d).',
     [os.path.join('..', D, 'siderophore_assays_digitised.tsv'), 'isolates_16S_identification.tsv',
      os.path.join('..', D, 'isolates_phylogeny', 'reference_selection.tsv')]),
]
HDR = PatternFill('solid', fgColor='1F4E78')


def val(x):
    try:
        f = float(x)
        return int(f) if f.is_integer() and 'e' not in x.lower() and '.' not in x else f
    except ValueError:
        return {'TRUE': True, 'FALSE': False}.get(x, x)


wb = openpyxl.Workbook()
c = wb.active; c.title = 'Contents'
c.append(['Supplementary Tables — Arctic rhizosphere bacteriome and siderophore potential (Ny-Ålesund, Svalbard; 19 samples, 4 locations)'])
c['A1'].font = Font(bold=True, size=12)
for name, title, files in SHEETS:
    c.append([name, title])
    ws = wb.create_sheet(name)
    ws.append([title]); ws['A1'].font = Font(bold=True); ws.append([])
    for f in files:
        p = os.path.normpath(os.path.join(T, f))
        if not os.path.exists(p):
            print('missing', p); continue
        rows = list(csv.reader(open(p, encoding='utf-8'), delimiter='\t'))
        ws.append([os.path.basename(p).replace('.tsv', '')]); ws.cell(ws.max_row, 1).font = Font(italic=True, color='555555')
        ws.append(rows[0])
        for cell in ws[ws.max_row]:
            cell.font = Font(bold=True, color='FFFFFF'); cell.fill = HDR; cell.alignment = Alignment(wrap_text=True)
        for r in rows[1:]:
            ws.append([val(x) for x in r])
        ws.append([]); ws.append([])
    ws.column_dimensions['A'].width = 28
    for col in 'BCDEFGHIJ':
        ws.column_dimensions[col].width = 16
c.append([])
c.append(['Supplementary Data 1: Arctic_rhizosphere_19samples_ASV_tables.xlsx (ASV taxonomy, counts, sequences).'])
c.append(['Supplementary Data 2: 16S rRNA gene reads/contigs of S1-16 and S8-16, alignment and IQ-TREE files.'])
c.column_dimensions['A'].width = 22; c.column_dimensions['B'].width = 150
os.makedirs('supplementary', exist_ok=True)
wb.save('supplementary/Supplementary_Tables_S1-S9.xlsx')
print('saved supplementary/Supplementary_Tables_S1-S9.xlsx')
