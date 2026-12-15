nextflow.enable.types = true

// mafft and ortho in different container
// gffread
// eggnog

params {
    // one row per taxon: clade, taxon, lifestyle, busco_lineage, reference_only, max_genomes
    input: Path = "${projectDir}/input/genomes.tsv"
    genomes: String = "${projectDir}/input/genomes/*.fna"
    odb: String = 'odb12.2'
}


// NCBI metadata for one taxon (= one row of genomes.tsv)
process download_summary {
    tag "${meta.taxon}"

    input:
    meta: Map

    output:
    tuple(meta, file("${meta.taxon.replace(' ', '_')}.json"))

    script:
    def reference = meta.reference_only == 'true' ? '--reference' : ''
    // quotes around taxon: "Buchnera aphidicola" would otherwise split into two args
    """
    datasets summary genome taxon "${meta.taxon}" \\
        --assembly-level complete \\
        --annotated \\
        --assembly-source refseq \\
        ${reference} \\
        --limit ${meta.max_genomes} \\
        > ${meta.taxon.replace(' ', '_')}.json
    """
}


// compleasm is a tool that's similar to busco and runs on the same database
process compleasm_db {
    tag "${lineage}_${params.odb}"

    input:
    lineage: String

    output:
    file("${lineage}_${params.odb}")

    script:
    // compleasm always pulls eukaryota + placement_files too — keep only our lineage
    """
    compleasm download --odb ${params.odb} ${lineage}
    """
}


process compleasm {
    tag "${genome.baseName}"
    cpus 4

    input:
    genome: Path
    lineage: String
    lineage_db: Path

    output:
    file("${genome.baseName}_${lineage}")

    script:
    // -L must point at the folder *containing* <lineage>_<odb>
    """
    #mkdir lib && ln -s \$(realpath ${lineage_db}) lib/
    compleasm run \\
        -a ${genome} \\
        -o ${genome.baseName}_${lineage} \\
        -l ${lineage} \\
        --odb ${params.odb} \\
        -L db/compleasm \\
        -t ${task.cpus}
    """
}

process stats {
    // should take a lineage and calculates a lineage summary
    // now makes a pooled over lineages

    input:
        genome: Path
        //lineage: String

    output:
        file ('global_summary.tsv')
    script:
        """
        seqkit stats -a -T $genome > global_summary.tsv
        """
}

process fasttree {
    
    container: "fasttree 2.1"

    input:
      alignment: Path
      lineage: String
    output:
        file('${lineage}_tree.nwk')

    script:
    """
    fasttree  -gamma -gtr -nt $alignment \\
        > ${lineage}_tree.nwk
    """
}

process mafft {
  container: "kontener z mafft"
  
  input:
    genome: Path
    lineage: String
  output:
    file('${lineage}_aligned.fasta')
  script:
   ```mafft $genome > ${lineage}_aligned.fasta
   ```
}

workflow {
    main:
    taxa_ch = channel.fromList(params.input.splitCsv(header: true, sep: '\t'))

    summary_ch = download_summary(taxa_ch)

    // one lineage for now; per-genome lineage once genomes carry clade metadata
    // narazie jeden lineage, potem 
    
    //lineage  = taxa_ch.map { row -> row.busco_lineage }
    lineage = 'enterobacterales'
    db      = compleasm_db(lineage)

    compleasm_ch = compleasm(channel.fromPath(params.genomes), lineage, db)

    stats_ch = stats(channel.fromPath(params.genomes))

    algn_ch = mafft(channel.fromPath(params.genomes), lineage)

    tree_ch = fasttree(algn_ch, lineage)

    publish:
    summaries = summary_ch
    compleasm = compleasm_ch
    db = db
    stats = stats_ch
}

output {
    summaries {
        path { meta, _json -> "summaries/${meta.clade}" }
    }
    compleasm {
        path 'compleasm'
    }
    db { path 'db '}
    stats {path 'stats' }
}
