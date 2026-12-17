#!/usr/bin/env python3
# KEGG pathway + GO annotation of one reference genome
# usage: download_annotation.py <kegg code> <uniprot proteome> <genomic.gff> <output.tsv>
import sys
import urllib.request

kegg, uniprot, gff, out = sys.argv[1:5]


def fetch(url):
    return urllib.request.urlopen(url).read().decode().splitlines()


# KEGG gene -> pathways ("eco:b0114<TAB>path:eco00010"), eco00010 -> map00010 to share ids
pathway = {}
for line in fetch(f"https://rest.kegg.jp/link/pathway/{kegg}"):
    gene, p = line.split('\t')
    p = 'map' + p[-5:]
    if p.startswith(('map011', 'map012')):
        continue
    pathway.setdefault(gene.split(':')[1], []).append(p)

# KEGG gene -> GO terms, from UniProt ("eco:b1109;ecj:JW1095;<TAB>GO:0005886; GO:0008137")
go = {}
for line in fetch(f"https://rest.uniprot.org/uniprotkb/stream?query=proteome:{uniprot}&fields=xref_kegg,go_id&format=tsv")[1:]:
    kegg_ids, terms = line.split('\t')
    for k in kegg_ids.split(';'):
        if k.startswith(kegg + ':') and terms:
            go[k.split(':')[1]] = terms.replace(' ', '')

# KEGG/UniProt use gene ids (b0001, Fjoh_0001), OrthoFinder uses protein ids (NP_..., WP_...)
# gene line has the KEGG id, CDS line has protein_id + Parent=<gene>
kegg_id = {}
with open(out, 'w') as f:
    print('protein\tpathway\tgo', file=f)
    for line in open(gff):
        if line.startswith('#'):
            continue
        col = line.split('\t')
        attr = dict(a.split('=', 1) for a in col[8].strip().split(';'))
        if col[2] == 'gene':
            kegg_id[attr['ID']] = attr.get('old_locus_tag', attr.get('locus_tag'))
        if col[2] == 'CDS' and 'protein_id' in attr:
            k = kegg_id[attr['Parent']]
            if k in pathway or k in go:
                print(attr['protein_id'], ','.join(pathway.get(k, [])), go.get(k, ''), sep='\t', file=f)
