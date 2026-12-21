nextflow.enable.types = true

// mafft and ortho in different container
// gffread
// eggnog

params {
    // one row per taxon: clade, taxon, label, lifestyle, busco_lineage, reference_only, max_genomes, kegg, uniprot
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

process download_genome {
    tag "${accession}" //tag on the screen, observing the process

    input:
    tuple(meta: Map, accession: String)

    output:
    // files are named <label>_<accession> for plots
    tuple(meta, file("${meta.label}_${accession}.fna"), file("${meta.label}_${accession}.gff"), file("${meta.label}_${accession}.faa"))

    script:
    """
    datasets download genome accession ${accession} \\
        --include genome,protein,gff3 \\
        --filename ${accession}.zip
    python -m zipfile -e ${accession}.zip .
    mv ncbi_dataset/data/${accession}/*_genomic.fna ${meta.label}_${accession}.fna
    mv ncbi_dataset/data/${accession}/genomic.gff ${meta.label}_${accession}.gff
    mv ncbi_dataset/data/${accession}/protein.faa ${meta.label}_${accession}.faa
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
    tuple(clade: String, alignment: Path)

    output:
    tuple(clade, file('species_tree.nwk'))

    script:
    """
    fasttree -lg -gamma ${alignment} > species_tree.nwk
    """
}

// single-copy orthologs shared by all proteomes of one clade
// + alignments
process orthofinder {
    tag "${clade}"
    label 'cont2'
    cpus 6

    input:
    tuple(clade: String, proteomes: Bag<Path>)

    output:
    sco = tuple(clade, file('Single_Copy_Ortholog_Sequences'))
    aln = tuple(clade, file('SpeciesTreeAlignment.fa'))
    orthologs = tuple(clade, file('Orthologs'))

    script:
    """
    mkdir proteomes
    ln -s \$(realpath ${proteomes.join(' ')}) proteomes/
    orthofinder -f proteomes -o of -n run -A mafft -t ${task.cpus}
    mv of/Results_run/Single_Copy_Ortholog_Sequences .
    mv of/Results_run/Orthologs .
    
    # changing orthofinder names to the species names
    w=of/Results_run/WorkingDirectory
    awk -F': ' 'NR==FNR {sub(/\\.faa\$/,"",\$2); id[\$1]=\$2; next} /^>/ {print ">" id[substr(\$0,2)]; next} 1' \\
        \$w/SpeciesIDs.txt \$w/Alignments_ids/SpeciesTreeAlignment.fa > SpeciesTreeAlignment.fa
    """
}

// species tree + KEGG pathway heatmap
process plot_tree {
    tag "${clade}"

    input:
    tuple(clade: String, tree: Path)
    annotation_long: Path

    output:
    tuple(clade, file("${clade}_tree.pdf"))

    script:
    """
    heat_mapa_drzewo.R ${clade} ${tree} ${annotation_long}
    """
}

// KEGG pathway + GO annotation for clade reference
process download_annotation {
    tag "${meta.kegg}"
    maxForks 1   // avoid http errors
    maxRetries 3

    input:
    tuple(meta: Map, gff: Path)

    output:
    file("${meta.clade}.${gff.baseName}.ref.tsv")

    script:
    """
    download_annotation.py ${meta.kegg} ${meta.uniprot} ${gff} ${meta.clade}.${gff.baseName}.ref.tsv
    """
}

// copy the clade's reference annotation onto every genome of that clade
process transfer_annotation {
    tag "${clade}"

    input:
    tuple(clade: String, orthologs: Path, ref: Path)

    output:
    tuple(clade, files('*.annotation.tsv'))

    script:
    // ref.name = <clade>.<accession>.ref.tsv
    def ref_acc = ref.name.replace("${clade}.", '').replace('.ref.tsv', '')
    """
    transfer_annotation.py ${ref_acc} ${ref} ${orthologs}
    """
}

// long table: one row per genome and pathway/GO term
process merge_annotation {
    input:
    annotations: Bag<Path>
    genomes: Bag<String>

    output:
    file('annotation_long.tsv')

    script:
    """
    merge_annotation.py '${genomes.join(';')}' ${annotations.join(' ')}
    """
}

// GO enrichment of genes lost
process enrichment {
    tag "${clade}"

    input:
    tuple(clade: String, orthologs: Path, ref: Path)
    annotation_long: Path

    output:
    tuple(clade, file("${clade}_go_enrichment.tsv"), file("${clade}_go_enrichment.pdf"))

    script:
    // ref.name = <clade>.<accession>.ref.tsv
    def ref_acc = ref.name.replace("${clade}.", '').replace('.ref.tsv', '')
    """
    enrichment.R ${clade} ${ref_acc} ${orthologs} ${ref} ${annotation_long}
    """
}

// genome size vs GC%
process plot_genomes {
    input:
    stats: Path
    annotation_long: Path

    output:
    file('genome_size_gc.pdf')

    script:
    """
    genome_plot.R ${stats} ${annotation_long}
    """
}

// KEGG pathways kept in every genome, relative to the clade reference
process plot_heatmap {
    tag "${clade}"

    input:
    clade: String
    annotation_long: Path

    output:
    tuple(clade, file("${clade}_pathway_heatmap.pdf"))

    script:
    """
    heatmap.R ${clade} ${annotation_long}
    """
}

// one pdf per clade: genome size vs GC (all genomes), the clade's tree and GO enrichment
process report {
    tag "${clade}"

    input:
    tuple(clade: String, tree: Path, heatmap: Path, enrichment: Path)
    genome_plot: Path

    output:
    file("${clade}_report.pdf")

    script:
    """
    pdfunite ${genome_plot} ${tree} ${heatmap} ${enrichment} ${clade}_report.pdf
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
            genome_ch.map { _meta, fna, _gff, _faa -> fna }.collect()
    )

    // one orthofinder run per clade
    of_ch = orthofinder(
        genome_ch
            .map { meta, _fna, _gff, faa -> tuple(meta.clade, faa) }
            .groupBy()
    )

    tree_ch = fasttree(of_ch.aln)


    // annotation references = rows of genomes.tsv with a kegg code
    ref_annot_ch = download_annotation(
        genome_ch
            .filter { meta, _fna, _gff, _faa -> meta.kegg != '-' }
            .map { meta, _fna, gff, _faa -> tuple(meta, gff) }
    )

    // (clade, orthologs, reference table)
    paired_ch = of_ch.orthologs
        .map { clade, orthologs -> tuple(clade, orthologs) }
        .combine(ref_annot_ch)
        .filter { clade, _orthologs, ref -> ref.name.startsWith("${clade}.") }

    // get annotations based on the protein alignments to the reference genomes
    annot_ch = transfer_annotation(paired_ch)

    long_ch = merge_annotation(
        annot_ch.flatMap { _clade, files -> files }.collect(),
        genome_ch.map { meta, fna, _gff, _faa -> "${fna.baseName}|${meta.clade}|${meta.taxon}|${meta.lifestyle}" }.collect()
    )

    enrichment_ch = enrichment(paired_ch, long_ch)

    tree_plot_ch = plot_tree(tree_ch, long_ch)

    genome_plot_ch = plot_genomes(stats_ch, long_ch)
    heatmap_ch = plot_heatmap(tree_ch.map { clade, _tree -> clade }, long_ch)

    // (clade, tree pdf, heatmap pdf, enrichment pdf)
    report_ch = report(
        tree_plot_ch
            .map { clade, tree -> tuple(clade, tree) }
            .combine(heatmap_ch.map { _clade, pdf -> pdf })
            .filter { clade, _tree, hm -> hm.name == "${clade}_pathway_heatmap.pdf" }
            .map { clade, tree, hm -> tuple(clade, tree, hm) }
            .combine(enrichment_ch.map { _clade, _tsv, pdf -> pdf })
            .filter { clade, _tree, _hm, enr -> enr.name == "${clade}_go_enrichment.pdf" },
        genome_plot_ch
    )

    publish:
    summaries = summary_ch
    tree_plot = tree_plot_ch
    genome_plot = genome_plot_ch
    heatmap = heatmap_ch
    enrichment = enrichment_ch.map { clade, _tsv, pdf -> tuple(clade, pdf) }
    report = report_ch
}

output {
    summaries {
        path { meta, _json -> "summaries/${meta.clade}" }
    }
    tree_plot {
        path { clade, _pdf -> "plots/${clade}" }
    }
    genome_plot { path 'plots' }
    heatmap {
        path { clade, _pdf -> "plots/${clade}" }
    }
    enrichment {
        path { clade, _pdf -> "plots/${clade}" }
    }
    report { path '.' }
}
