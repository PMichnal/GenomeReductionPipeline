#!/usr/bin/env python3
# copy the reference annotation onto every genome of the clade through OrthoFinder orthologs
# a protein with several annotated orthologs takes the first one
# usage: transfer_annotation.py <reference accession> <reference .ref.tsv> <Orthologs dir>
import gzip
import sys

ref_acc, ref_table, orthologs = sys.argv[1:4]

ann = {}   # reference protein -> (pathway, go)
for line in open(ref_table).read().splitlines()[1:]:
    protein, pathway, go = line.split('\t')
    ann[protein] = (pathway, go)

# the reference keeps its own annotation
result = {ref_acc: dict(ann)}   # genome -> {protein -> (pathway, go)}

# Orthologs/<ref>.tsv.gz: Orthogroup, Species, <ref genes>, <orthologs in Species>
for line in gzip.open(f"{orthologs}/{ref_acc}.tsv.gz", 'rt').read().splitlines()[1:]:
    _og, species, ref_genes, target_genes = line.split('\t')
    for t in target_genes.split(', '):
        for r in ref_genes.split(', '):
            if r in ann:
                result.setdefault(species, {}).setdefault(t, ann[r])

for genome, proteins in result.items():
    with open(f"{genome}.annotation.tsv", 'w') as f:
        print('protein\tpathway\tgo', file=f)
        for protein, (pathway, go) in proteins.items():
            print(protein, pathway, go, sep='\t', file=f)
