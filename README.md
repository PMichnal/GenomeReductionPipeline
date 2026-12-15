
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

containers:
```
apptainer pull oras://community.wave.seqera.io/library/compleasm_eggnog-mapper_seqkit_ncbi-datasets-cli:672dd09b31438383
apptainer pull oras://community.wave.seqera.io/library/gffread_mafft_orthofinder:8e76e21da5d9febb

mv compleasm_eggnog-mapper_seqkit_ncbi-datasets-cli_672dd09b31438383.sif images/cont1.sif
mv gffread_mafft_orthofinder_8e76e21da5d9febb.sif images/cont2.sif
```
