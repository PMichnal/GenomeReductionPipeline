#!/usr/bin/env python3
# long table for the heatmap: one row per genome and pathway/GO term
# usage: merge_annotation.py '<acc|clade|taxon|lifestyle;...>' <*.annotation.tsv ...>
import os
import sys
from collections import Counter

# genome -> clade, taxon, lifestyle
info = {}
for row in sys.argv[1].split(';'):
    acc, *rest = row.split('|')
    info[acc] = rest

# proteins per (genome, type, term)
counts = Counter()
for name in sys.argv[2:]:
    genome = os.path.basename(name).removesuffix('.annotation.tsv')
    for line in open(name).read().splitlines()[1:]:
        _protein, pathway, go = line.split('\t')
        for term in filter(None, pathway.split(',')):
            counts[(genome, 'pathway', term)] += 1
        for term in filter(None, go.split(';')):
            counts[(genome, 'GO', term)] += 1

with open('annotation_long.tsv', 'w') as f:
    print('clade\ttaxon\tlifestyle\tgenome\ttype\tterm\tn_proteins', file=f)
    for (genome, kind, term), n in sorted(counts.items()):
        print(*info[genome], genome, kind, term, n, sep='\t', file=f)
