# Genome reduction in endosymbionts

Final project of the course **Potoki obliczeniowe w bioinformatyce**

A Nextflow pipeline that compares genome reduction in endosymbiotic bacteria from two clades: _Enterobacterales_ and _Flavobacteriales_.

Endosymbionts are bacteria that live inside the cells of their host, in our case insects. We compare them with their free-living relatives, to see how their genomes changed after they became dependent on a host, which genes are missing, and whether these are really the functions they no longer need inside the host.

We do this for two clades:
    - *_Enterobacterales_*: *Buchnera aphidicola* (endosymbiont) and *Escherichia coli* (free-living),  
    - *_Flavobacteriales_*: *Blattabacterium*, *Karelsulcia* (endosymbionts) and *Flavobacterium johnsoniae* (free-living)


# Steps of the pipeline 

| Process | Tool | Function |
|---|---|---|
| download_summary | NCBI Datasets | gets a list of available genomes and their metadata for every taxon (JSON) |
| download_genome | NCBI Datasets | downloads the sequence of every taxon genome from that list (FASTA) |
|compleasm_db| compleasm | downloads the BUSCO gene set for a lineage |
|compleasm| compleasm | checks which genes typical for the whole lineage (BUSCO) are complete/fragmented/missing in every downloaded genome |
| stats | SeqKit | calculates genome size, GC content |
| orthofinder | OrthoFinder, MAFFT | finds genes which are orthologs and aligns them |
| fasttree | FastTree | builds the phylogenetic tree from an alignment |


```
genomes.tsv -> download_summary -> download_genome  -> stats
                                                    -> compleasm_db -> compleasm
                                                    -> orthofinder -> fasttree           
```

# Requirements 
 - Nextflow (you can download it from envs/powb-next.yml)
 - Conda
 - Containers as follows:

|Container|Where we use it|
|--|--|
| cont1.sif | NCBI Datasets , compleasm, SeqKit, eggNOG-mapper |
| cont2.sif | OrthoFinder, MAFFT, FastTree, gffread |


# How to run 

```bash
# 1.Get the repository
git clone TU WKLEIMY NAS LINK JAK JUZ BEDZIE PUBLIC 
cd NAZWAPOTOKU

# 2. create and activate the envirionment 
conda env create --file envs/powb-next.yml
conda activate powb-next

# 3. download the containers
mkdir -p images
apptainer pull images/cont1.sif oras://community.wave.seqera.io/library/compleasm_eggnog-mapper_seqkit_ncbi-datasets-cli:672dd09b31438383
apptainer pull images/cont2.sif oras://community.wave.seqera.io/library/gffread_mafft_orthofinder:8e76e21da5d9febb 

#4. run the pipeline
nextflow run main.nf

```

To analyze other bacteria, edit `input/genomes.tsv`

# Output

All results are saved in `results/`:


OGARNAC RESULTS



## Authors
- Maria Trzcińska ([@trzcinkaa](https://github.com/trzcinkaa)) 
- Piotr Ślęzak
- Piotr Michnal ([@PMichnal](https://github.com/PMichnal))