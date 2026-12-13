import csv
from Bio import SeqIO
import os
D=os.path.join(os.environ.get('PROJECT_ROOT','.'),'data')  # run from project root; needs meta.tsv, hits.tsv, bac_ref_degap.fna (see 12a)
meta={l.split('\t')[0]:l.rstrip('\n').split('\t') for l in open('meta.tsv')}
hits=[l.split('\t') for l in open('hits.tsv')]
ref={r.id:str(r.seq) for r in SeqIO.parse('bac_ref_degap.fna','fasta')}
iso_name={'S19':'S1-16','S20':'S8-16'}
sel=[]
for s in ['S19','S20']:
    hs=sorted([h for h in hits if h[0]==s], key=lambda h:-float(h[2]))
    seen=set(); named=[]; unnamed=[]
    for h in hs:
        org=meta[h[1]][1]; sp=' '.join(org.split()[:2])
        if sp in seen: continue
        seen.add(sp)
        (unnamed if ' sp.' in org or org.split()[1] in ('sp.','bacterium') else named).append((h[1],sp,float(h[2])))
    pick=named[:7]+unnamed[:1]
    for p in pick: sel.append((p[0],p[1],s,p[2]))
anchors=['GCF_006094695.1','GCF_000238915.1','GCF_008764245.1','GCF_001591465.1']
for a in anchors:
    if a not in [x[0] for x in sel]: sel.append((a,' '.join(meta[a][1].split()[:2]),'anchor',None))
with open(f'{D}/isolates_phylogeny/reference_selection.tsv','w') as o:
    o.write('Accession\tOrganism\tSelected_for\tIdentity_to_contig_pct\tGTDB_taxonomy\n')
    for a,sp,s,i in sel: o.write(f"{a}\t{meta[a][1]}\t{iso_name.get(s,s)}\t{'' if i is None else i}\t{meta[a][4]}\n")
with open(f'{D}/isolates_phylogeny/isolates_and_references.fasta','w') as o:
    for s in ['S19','S20']:
        q=str(next(SeqIO.parse(f'{D}/isolates_sanger/{s}_contig.fasta','fasta')).seq)
        o.write(f'>ISO_{iso_name[s]}\n{q}\n')
    for a,sp,s,i in sel:
        o.write(f">{a}\n{ref[a]}\n")
for x in sel: print(x)
