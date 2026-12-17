Notes:
at least 4 genomes for each clade


# containers

container1 has:
    - eggnog mapper
    - compleasm
    - ncbi-datasets-cli
    - seqkit

container2 has:
    - mafft
    - gffread
    - orthofinder
    - fasttree

containers:
```
apptainer pull oras://community.wave.seqera.io/library/compleasm_eggnog-mapper_seqkit_ncbi-datasets-cli:672dd09b31438383
apptainer pull oras://community.wave.seqera.io/library/fasttree_gffread_mafft_orthofinder:2e242988404c1be6

mv compleasm_eggnog-mapper_seqkit_ncbi-datasets-cli_672dd09b31438383.sif images/cont1.sif
mv fasttree_gffread_mafft_orthofinder:2e242988404c1be6.sif images/cont2.sif
```
