# Genome reduction in endosymbionts

A Nextflow pipeline that compares genome reduction in endosymbiotic bacteria with their free-living relatives: how the genomes changed after the bacteria became dependent on an insect host, which genes are missing, and which functions they carry.

- *Enterobacterales*: *Buchnera aphidicola* (endosymbiont), *Escherichia coli* (free-living)
- *Flavobacteriales*: *Blattabacterium*, *Karelsulcia* (endosymbionts), *Flavobacterium johnsoniae* (free-living)

For every clade it downloads the genomes, checks their completeness, finds orthologs, builds a species tree, transfers KEGG/GO annotation from the free-living reference and tests which GO terms are enriched among the lost genes.

## How to run

Requires Linux, conda and an internet connection.

```bash
# 1. get the repository
git clone https://github.com/PMichnal/potoknazwadozmiany.git
cd potoknazwadozmiany

# 2. create and activate the environment (Nextflow + Apptainer)
conda env create --file envs/powb-next.yml
conda activate powb-next

# 3. run the pipeline
nextflow run main.nf                              # small set, Enterobacterales only
nextflow run main.nf --input input/genomes2.tsv   # bigger set, both clades
```

Container images are pulled automatically on the first run and cached in `images/`.

To analyze other bacteria, edit `input/genomes.tsv` (one row per taxon). Each clade needs at least 4 genomes (including one reference with a KEGG code and a UniProt proteome).

Results are saved in `results/`: one `<clade>_report.pdf` per clade, single plots in `plots/` and genome metadata in `summaries/`.

## Versions and citations

| Tool | Version | Used for | Citation |
|---|---|---|---|
| Nextflow | 26.10.7 | workflow | Di Tommaso et al. 2017, [10.1038/nbt.3820](https://doi.org/10.1038/nbt.3820) |
| Apptainer | 1.6.0 | containers | Kurtzer et al. 2017, [10.1371/journal.pone.0177459](https://doi.org/10.1371/journal.pone.0177459) |
| NCBI Datasets | 18.42.0 | genome download | O'Leary et al. 2024, [10.1038/s41597-024-03571-y](https://doi.org/10.1038/s41597-024-03571-y) |
| compleasm | 0.2.10 | genome completeness | Huang & Li 2023, [10.1093/bioinformatics/btad595](https://doi.org/10.1093/bioinformatics/btad595) |
| SeqKit | 2.14.0 | genome size, GC content | Shen et al. 2024, [10.1002/imt2.191](https://doi.org/10.1002/imt2.191) |
| OrthoFinder | 3.2 | orthologs | Emms et al. 2025, [10.1101/2025.07.15.664860](https://doi.org/10.1101/2025.07.15.664860) |
| DIAMOND | 2.1.10 | sequence search in OrthoFinder | Buchfink et al. 2021, [10.1038/s41592-021-01101-x](https://doi.org/10.1038/s41592-021-01101-x) |
| MAFFT | 7.525 | alignment in OrthoFinder | Katoh & Standley 2013, [10.1093/molbev/mst010](https://doi.org/10.1093/molbev/mst010) |
| FastTree | 2.2.0 | species tree | Price et al. 2010, [10.1371/journal.pone.0009490](https://doi.org/10.1371/journal.pone.0009490) |
| ggtree | 4.0.4 | tree plot | Yu et al. 2017, [10.1111/2041-210X.12628](https://doi.org/10.1111/2041-210X.12628) |
| clusterProfiler | 4.18.4 | GO enrichment | Wu et al. 2021, [10.1016/j.xinn.2021.100141](https://doi.org/10.1016/j.xinn.2021.100141) |
| Poppler | 25.07.0 | merging PDFs | [poppler.freedesktop.org](https://poppler.freedesktop.org) |

Databases:

- BUSCO lineages odb12.2 (downloaded by compleasm): Tegenfeldt et al. 2025, [10.1093/nar/gkae987](https://doi.org/10.1093/nar/gkae987)
- KEGG: Kanehisa et al. 2025, [10.1093/nar/gkae909](https://doi.org/10.1093/nar/gkae909)
- UniProt: The UniProt Consortium 2025, [10.1093/nar/gkae1010](https://doi.org/10.1093/nar/gkae1010)
- Gene Ontology: The Gene Ontology Consortium 2023, [10.1093/genetics/iyad031](https://doi.org/10.1093/genetics/iyad031)

## Authors

- Maria Trzcińska ([@trzcinkaa](https://github.com/trzcinkaa))
- Piotr Ślęzak ([@sledz7](https://github.com/sledz7))
- Piotr Michnal ([@PMichnal](https://github.com/PMichnal))
