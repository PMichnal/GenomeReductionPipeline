nextflow.enable.types = true

// mafft and ortho in different container
// gffread
// eggnog

params {
    // one row per taxon: clade, taxon, lifestyle, busco_lineage, reference_only, max_genomes
    input: Path = "${projectDir}/input/genomes.tsv"
    genomes: String = "${projectDir}/input/genomes/*.fna"
    odb: String = 'odb12.2'
    egg_db: Path = "${projectDir}/eggnog/db.dmnd"
    egg_db_dir: Path = "${projectDir}/eggnog"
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

process download_genome {
    tag "${accession}" //tag on the screen, observing the process

    input:
    tuple(meta: Map, accession: String)

    output:
    tuple(meta, file("${accession}.fna"), file("${accession}.gff"), file("${accession}.faa"))

    script:
    """
    datasets download genome accession ${accession} \\
        --include genome,protein,gff3 \\
        --filename ${accession}.zip
    python -m zipfile -e ${accession}.zip .
    mv ncbi_dataset/data/${accession}/*_genomic.fna ${accession}.fna
    mv ncbi_dataset/data/${accession}/genomic.gff ${accession}.gff
    mv ncbi_dataset/data/${accession}/protein.faa ${accession}.faa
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
    // compleasm always pulls eukaryota + placement_files too - keep only our lineage
    """
    compleasm download -L ${lineage}_${params.odb} --odb ${params.odb} ${lineage}
    """
}


process compleasm {
    tag "${proteins.baseName}"
    cpus 4

    input:
    tuple(lineage: String, proteins: Path, lineage_db: Path)

    output:
    file("${proteins.baseName}_${lineage}")

    script:
    """
    compleasm protein \\
        -p ${proteins} \\
        -o ${proteins.baseName}_${lineage} \\
        -l ${lineage} \\
        --odb ${params.odb} \\
        -L ${lineage_db} \\
        -t ${task.cpus}
    """
}

process stats {
    // should take a lineage and calculates a lineage summary
    // now makes a pooled over lineages

    input:
        genomes: Bag<Path>
        //lineage: String

    output:
        file ('global_summary.tsv')
    script:
        """
        seqkit stats -a -T \$(realpath ${genomes.join(' ')}) > global_summary.tsv
        """
}

process fasttree {
    label 'cont2'

    input:
    alignment: Path

    output:
    file('species_tree.nwk')

    script:
    """
    fasttree -lg -gamma ${alignment} > species_tree.nwk
    """
}

// single-copy orthologs shared by all proteomes
process orthofinder {
    label 'cont2'
    cpus 6

    input:
    proteomes: Bag<Path>

    output:
    sco = file('Single_Copy_Ortholog_Sequences')
    aln = file('SpeciesTreeAlignment.fa')

    script:
    """
    mkdir proteomes
    ln -s \$(realpath ${proteomes.join(' ')}) proteomes/
    orthofinder -f proteomes -o of -n run -A mafft -t ${task.cpus}
    mv of/Results_run/Single_Copy_Ortholog_Sequences .
    
    # changing internal orthofinder names to the species names
    w=of/Results_run/WorkingDirectory
    awk -F': ' 'NR==FNR {sub(/\\.faa\$/,"",\$2); id[\$1]=\$2; next} /^>/ {print ">" id[substr(\$0,2)]; next} 1' \\
        \$w/SpeciesIDs.txt \$w/Alignments_ids/SpeciesTreeAlignment.fa > SpeciesTreeAlignment.fa
    """
}

process plot_tree {
    input:
    tree: Path

    output:
    file('tree.pdf')

    script:
    """
    #!/usr/bin/env Rscript
    library(ggtree)
    t <- read.tree("${tree}")
    p <- ggtree(t) + geom_tiplab()
    ggsave("tree.pdf", p, width = 8, height = 6)
    """
}

process eggnogmapper {
    tag "$meta.id"
    label 'process_high'

    input:
    tuple(meta: Map, fasta: Path)
    tuple val(search_mode), path(db)
    path(eggnog_data_dir)

    output:
    tuple val(meta), path("*.emapper.annotations")   , emit: annotations
    // emapper.py --version reports the enclosing repository's git tag when the package sits inside one, as it does under conda.
    tuple val("${task.process}"), val('eggnog-mapper'), eval('python -c "from importlib.metadata import version; import sys; print(version(sys.argv[1]))" eggnog-mapper'), topic: versions, emit: versions_eggnogmapper

    when:
    task.ext.when == null || task.ext.when

    script:
    def args          = task.ext.args   ?: ''
    def prefix        = task.ext.prefix ?: "${meta.id}"
    def is_compressed = fasta.extension == '.gz'
    def fasta_name    = is_compressed ? fasta.baseName : "$fasta"
    def db_flags = ['diamond': '--dmnd_db', 'novel_fams': '--dmnd_db', 'mmseqs': '--mmseqs_db', 'hmmer': '--database', 'no_search': '--annotate_hits_table', 'cache': '--cache']
    def db_path  = (db instanceof Path && db.isDirectory()) ? "${db}/${db.name}"                    : "$db"
    def db_arg   = db && db_flags[search_mode]              ? "${db_flags[search_mode]} ${db_path}" : ''
    def dbmem    = task.memory.toMega() > 40000             ? '--dbmem'                             : ''
    """
    if [ "$is_compressed" == "true" ]; then
        gzip -c -d $fasta > $fasta_name
    fi

    emapper.py \\
        $args \\
        --cpu ${task.cpus} \\
        -i ${fasta_name} \\
        --data_dir ${eggnog_data_dir} \\
        -m ${search_mode} \\
        $db_arg \\
        ${dbmem} \\
        --output ${prefix}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo $args

    touch ${prefix}.emapper.annotations
    """
}

workflow {
    main:
    taxa_ch = channel.fromList(params.input.splitCsv(header: true, sep: '\t'))

    summary_ch = download_summary(taxa_ch)

    acc_ch = summary_ch.flatMap { meta, json ->
        def data = new groovy.json.JsonSlurper().parse(json) as Map
        data.reports.collect { r -> tuple(meta, r.accession) }
    }

    genome_ch = download_genome(acc_ch)

    // one db download per distinct lineage, then pair each proteome with lineage
    db = compleasm_db(taxa_ch.map { row -> row.busco_lineage }.unique())

    compleasm_ch = compleasm(
        genome_ch
            .map { meta, _fna, _gff, faa -> tuple(meta.busco_lineage, faa) }
            .combine(db)
            .filter { lin, _faa, lin_db -> lin_db.name == "${lin}_${params.odb}" }
    )

    stats_ch = stats(
            genome_ch.map { _meta, _fna, _gff, faa -> faa }.collect()
    )

    of_ch = orthofinder(genome_ch.map { _meta, _fna, _gff, faa -> faa }.collect())

    tree_ch = fasttree(of_ch.aln)
    tree_plot_ch = plot_tree(tree_ch)

    

    eggnog_ch = eggnogmapper(
        channel.fromPath(params.genomes),channel.of(tuple(val ("--dmnd_db"), file(params.egg_db))), 
        channel.fromList(params.egg_db_dir))

    publish:
    summaries = summary_ch
    genomes = genome_ch
    compleasm = compleasm_ch
    orthologs = of_ch.sco
    alignment = of_ch.aln
    tree = tree_ch
    tree_plot = tree_plot_ch
    db = db
    stats = stats_ch
}

output {
    summaries {
        path { meta, _json -> "summaries/${meta.clade}" }
    }
    genomes {
        path { meta, _fna, _gff, _faa -> "genomes/${meta.clade}" }
    }
    compleasm {
        path 'compleasm'
    }
    orthologs { path 'orthofinder' }
    alignment { path 'orthofinder' }
    tree { path 'tree' }
    tree_plot {path 'tree' }
    db { path 'db '}
    stats {path 'stats' }
}
