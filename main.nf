nextflow.enable.types = true

// mafft and ortho in different container
// gffread
// eggnog

params {
    // one row per taxon: clade, taxon, lifestyle, busco_lineage, reference_only, max_genomes, kegg, uniprot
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

// to add: heatmaps
process plot_tree {
    input:
    tuple(clade: String, tree: Path)

    output:
    tuple(clade, file('tree.pdf'))

    script:
    """
    #!/usr/bin/env Rscript
    library(ggtree)
    t <- read.tree("${tree}")
    p <- ggtree(t) + geom_tiplab()
    ggsave("tree.pdf", p, width = 8, height = 6)
    """
}

// KEGG pathway + GO annotation for clade reference
// KO from KEGG, GO from UniProt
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
    #!/usr/bin/env python3
    import urllib.request

    def fetch(url):
        return urllib.request.urlopen(url).read().decode().splitlines()

    # 1. KEGG gene -> pathways   ("eco:b0114<TAB>path:eco00010")
    #    eco00010 / fjo00010 -> map00010 to share ids
    pathway = {}
    for line in fetch("https://rest.kegg.jp/link/pathway/${meta.kegg}"):
        gene, p = line.split('\\t')
        p = 'map' + p[-5:]
        pathway.setdefault(gene.split(':')[1], []).append(p)

    # 2. KEGG gene -> GO terms, from UniProt
    # ("eco:b1109;ecj:JW1095;<TAB>GO:0005886; GO:0008137")
    go = {}
    for line in fetch("https://rest.uniprot.org/uniprotkb/stream?query=proteome:${meta.uniprot}&fields=xref_kegg,go_id&format=tsv")[1:]:
        kegg_ids, terms = line.split('\\t')
        for k in kegg_ids.split(';'):
            if k.startswith('${meta.kegg}:') and terms:
                go[k.split(':')[1]] = terms.replace(' ', '')

    # KEGG/UniProt use gene ids (b0001, Fjoh_0001)
    # orthooinder uses protein ids (NP_..., WP_...)
    kegg_id = {}   # gene -> KEGG id
    with open("${meta.clade}.${gff.baseName}.ref.tsv", 'w') as f:
        print('protein\\tpathway\\tgo', file=f)
        for line in open("${gff}"):
            if line.startswith('#'):
                continue
            col = line.split('\\t')
            attr = dict(a.split('=', 1) for a in col[8].strip().split(';'))
            if col[2] == 'gene':
                kegg_id[attr['ID']] = attr.get('old_locus_tag', attr.get('locus_tag'))
            if col[2] == 'CDS' and 'protein_id' in attr:
                k = kegg_id[attr['Parent']]
                if k in pathway or k in go:
                    print(attr['protein_id'], ','.join(pathway.get(k, [])), go.get(k, ''), sep='\\t', file=f)
    """
}

// copy the clade's reference annotation onto every genome of that clade through orthofinder
// !!! a protein with several annotated orthologs takes the first one
process transfer_annotation {
    tag "${clade}"

    input:
    tuple(clade: String, orthologs: Path, ref: Path)

    output:
    tuple(clade, files('*.annotation.tsv'))

    script:
    """
    #!/usr/bin/env python3
    import gzip

    # reference table is named <clade>.<accession>.ref.tsv
    ref_acc = "${ref.name}".removeprefix("${clade}.").removesuffix('.ref.tsv')

    ann = {}   # reference protein -> (pathway, go)
    for line in open("${ref}").read().splitlines()[1:]:
        protein, pathway, go = line.split('\\t')
        ann[protein] = (pathway, go)

    # refernece doesn't need transfer
    result = {ref_acc: dict(ann)}   # genome -> {protein -> (pathway, go)}

    # Orthologs/<ref>.tsv.gz: Orthogroup, Species, <ref genes>, <orthologs in Species>
    for line in gzip.open(f"${orthologs}/{ref_acc}.tsv.gz", 'rt').read().splitlines()[1:]:
        _og, species, ref_genes, target_genes = line.split('\\t')
        for t in target_genes.split(', '):
            for r in ref_genes.split(', '):
                if r in ann:
                    result.setdefault(species, {}).setdefault(t, ann[r])

    for genome, proteins in result.items():
        with open(f"{genome}.annotation.tsv", 'w') as f:
            print('protein\\tpathway\\tgo', file=f)
            for protein, (pathway, go) in proteins.items():
                print(protein, pathway, go, sep='\\t', file=f)
    """
}

// long format for the heatmap: one row per genome and pathway/GO term
process merge_annotation {
    input:
    annotations: Bag<Path>
    genomes: Bag<String>

    output:
    file('annotation_long.tsv')

    script:
    """
    #!/usr/bin/env python3
    import os
    from collections import Counter

    # genome -> clade, taxon, lifestyle
    info = {}
    for row in '${genomes.join('\\n')}'.split('\\n'):   # one line, real newlines would break the indentation
        acc, *rest = row.split('\\t')
        info[acc] = rest

    # proteins per (genome, type, term)
    counts = Counter()
    for name in "${annotations.join(' ')}".split():
        genome = os.path.basename(name).removesuffix('.annotation.tsv')
        for line in open(name).read().splitlines()[1:]:
            _protein, pathway, go = line.split('\\t')
            for term in filter(None, pathway.split(',')):
                counts[(genome, 'pathway', term)] += 1
            for term in filter(None, go.split(';')):
                counts[(genome, 'GO', term)] += 1

    with open('annotation_long.tsv', 'w') as f:
        print('clade\\ttaxon\\tlifestyle\\tgenome\\ttype\\tterm\\tn_proteins', file=f)
        for (genome, kind, term), n in sorted(counts.items()):
            print(*info[genome], genome, kind, term, n, sep='\\t', file=f)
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
    tree_plot_ch = plot_tree(tree_ch)


    // annotation references = rows of genomes.tsv with a kegg code
    ref_annot_ch = download_annotation(
        genome_ch
            .filter { meta, _fna, _gff, _faa -> meta.kegg != '-' }
            .map { meta, _fna, gff, _faa -> tuple(meta, gff) }
    )

    // get annotations based on the protein alignments to the reference genomes
    annot_ch = transfer_annotation(
        of_ch.orthologs
            .map { clade, orthologs -> tuple(clade, orthologs) }
            .combine(ref_annot_ch)
            .filter { clade, _orthologs, ref -> ref.name.startsWith("${clade}.") }
    )

    long_ch = merge_annotation(
        annot_ch.flatMap { _clade, files -> files }.collect(),
        genome_ch.map { meta, fna, _gff, _faa -> "${fna.baseName}\t${meta.clade}\t${meta.taxon}\t${meta.lifestyle}" }.collect()
    )

    publish:
    summaries = summary_ch
    genomes = genome_ch
    compleasm = compleasm_ch
    orthologs = of_ch.sco
    ortholog_tables = of_ch.orthologs
    alignment = of_ch.aln
    tree = tree_ch
    tree_plot = tree_plot_ch
    db = db
    stats = stats_ch
    annotation = annot_ch
    annotation_long = long_ch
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
    orthologs {
        path { clade, _sco -> "orthofinder/${clade}" }
    }
    ortholog_tables {
        path { clade, _orthologs -> "orthofinder/${clade}" }
    }
    alignment {
        path { clade, _aln -> "orthofinder/${clade}" }
    }
    tree {
        path { clade, _tree -> "tree/${clade}" }
    }
    tree_plot {
        path { clade, _pdf -> "tree/${clade}" }
    }
    db { path 'db '}
    stats {path 'stats' }
    annotation {
        path { clade, _ann -> "annotation/${clade}" }
    }
    annotation_long { path 'annotation' }
}
