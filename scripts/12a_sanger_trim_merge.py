import subprocess, gzip, csv, sys
from Bio import SeqIO, Align
from Bio.Seq import Seq
import os
D=os.path.join(os.environ.get('PROJECT_ROOT','.'),'data','isolates_sanger')  # run from project root
# bac_ref_degap.fna = degapped PICRUSt2 bacterial 16S reference (default_files/bacteria/bac_ref/bac_ref.fna)
ref={r.id:str(r.seq) for r in SeqIO.parse('bac_ref_degap.fna','fasta')}
al=Align.PairwiseAligner(); al.mode='local'; al.match_score=2; al.mismatch_score=-3; al.open_gap_score=-6; al.extend_gap_score=-2
def best_hit(seq, name):
    open('q.fa','w').write(f'>{name}\n{seq}\n')
    subprocess.run(['vsearch','--usearch_global','q.fa','--db','bac_ref_degap.fna','--id','0.7','--maxaccepts','50','--maxrejects','500','--blast6out','h.tsv','--quiet','--threads','2'],check=True)
    rows=[l.split('\t') for l in open('h.tsv')]
    rows.sort(key=lambda r:-float(r[2])); return rows
def trim(seq, refseq, win=40, thr=0.80):
    a=al.align(seq, refseq)[0]
    # per-query-position match flags
    flag=[None]*len(seq)
    for (qs,qe),(rs,re_) in zip(*a.aligned):
        for i in range(qe-qs): flag[qs+i]= seq[qs+i]==refseq[rs+i]
    f=[1 if x else 0 for x in flag]
    ok=[ (sum(f[i:i+win])/win)>=thr for i in range(len(seq)-win+1)]
    good=[i for i,v in enumerate(ok) if v]
    if not good: return 0,0
    return good[0], good[-1]+win
out=[]
for s in ['S19','S20']:
    F=str(next(SeqIO.parse(f'{D}/{s}_F.fasta','fasta')).seq).upper()
    R=str(next(SeqIO.parse(f'{D}/{s}_R.fasta','fasta')).seq).upper()
    Rrc=str(Seq(R).reverse_complement())
    hF=best_hit(F,s+'F')[0]; hR=best_hit(Rrc,s+'R')[0]
    fs,fe=trim(F,ref[hF[1]]); rs,re_=trim(Rrc,ref[hR[1]])
    Ft=F[fs:fe]; Rt=Rrc[rs:re_]
    a=al.align(Ft,Rt)[0]
    # overlap: end of Rt aligns with start of Ft
    (fq0,fq1)=a.aligned[0][0]; (rq0,rq1)=a.aligned[1][0]
    contig = Rt[:rq0] + Ft[fq0:] if a.score>40 else None
    print(s,'F',len(F),'trim',fs,fe,'hit',hF[1],hF[2],'| Rrc',len(Rrc),'trim',rs,re_,'hit',hR[1],hR[2],'| overlap score',a.score,'F@',fq0,'R@',rq0,'contig',len(contig) if contig else None)
    open(f'{D}/{s}_contig.fasta','w').write(f'>{s}\n{contig}\n')
