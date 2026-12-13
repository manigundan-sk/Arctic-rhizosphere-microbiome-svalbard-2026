#!/usr/bin/env python3
"""Trim the MAFFT alignment to the region covered by both isolate contigs and keep columns >= 50% non-gap."""
import sys
inp, out = sys.argv[1], sys.argv[2]
seqs, name = {}, None
for l in open(inp):
    l = l.strip()
    if l.startswith('>'): name = l[1:]; seqs[name] = []
    elif l: seqs[name].append(l.upper())
seqs = {k: ''.join(v) for k, v in seqs.items()}
iso = [k for k in seqs if k.startswith('ISO_')]
def span(s):
    idx = [i for i, c in enumerate(s) if c != '-']
    return idx[0], idx[-1]
start = max(span(seqs[k])[0] for k in iso); end = min(span(seqs[k])[1] for k in iso)
n = len(seqs)
cols = [i for i in range(start, end + 1) if sum(seqs[k][i] != '-' for k in seqs) >= 0.5 * n]
with open(out, 'w') as f:
    for k, s in seqs.items(): f.write('>' + k + '\n' + ''.join(s[i] for i in cols) + '\n')
print(f'{n} sequences, {len(cols)} columns kept (alignment positions {start+1}-{end+1})')
