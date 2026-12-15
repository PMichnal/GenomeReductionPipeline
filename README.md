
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
```
