#!/usr/bin/env Rscript
# GO enrichment for clade
# usage: enrichment.R <clade> <reference accession> <Orthologs dir> <reference .ref.tsv> <annotation_long.tsv>

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(clusterProfiler)
})

args      <- commandArgs(trailingOnly = TRUE)
clade     <- args[1]
ref       <- args[2]
orth_dir  <- args[3]
ref_table <- args[4]
long      <- args[5]

# universe
ann      <- read.delim(ref_table)
universe <- ann$protein

# ortholog table: one row per ortholog group between the reference and another genome
orth <- read.delim(gzfile(file.path(orth_dir, paste0(ref, ".tsv.gz"))))
names(orth) <- c("orthogroup", "genome", "ref_genes", "orthologs")

# retained = reference genes that have an ortholog in that genome
retained <- orth |>
  separate_longer_delim(ref_genes, ", ") |>
  mutate(ref_genes = sub(paste0("^", ref, "_"), "", ref_genes)) |>
  distinct(genome, ref_genes)

# lost = universe minus retained
# named list per genome
lost <- retained |>
  group_by(genome) |>
  summarise(genes = list(setdiff(universe, ref_genes))) |>
  tibble::deframe()

# keep only endosymbionts of this clade
info <- read.delim(long) |> distinct(clade, genome, lifestyle)
endo <- info$genome[info$lifestyle == "endosymbiont" & info$clade == clade]
lost <- lost[names(lost) %in% endo]

# GO terms with their ancestors
# biological process
go2gene <- ann |>
  separate_longer_delim(go, ";") |>
  filter(go != "") |>
  select(GO = go, Gene = protein)

t2g <- buildGOmap(go2gene)
bp  <- go2ont(unique(t2g$GO)) |> filter(Ontology == "BP")
t2g <- t2g |> filter(GO %in% bp$go_id) |> select(GO, Gene)
t2n <- go2term(unique(t2g$GO))

# maxGSSize: skip terms with more
res <- compareCluster(lost, fun = "enricher",
                      universe = universe, TERM2GENE = t2g, TERM2NAME = t2n,
                      maxGSSize = 150)

write.table(as.data.frame(res), paste0(clade, "_go_enrichment.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
p <- dotplot(res, showCategory = 10, label_format = 70) +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7),
                 axis.text.y = ggplot2::element_text(size = 9))
n_terms <- length(unique(p$data$Description))
ggplot2::ggsave(paste0(clade, "_go_enrichment.pdf"), p,
                width = 8 + 0.25 * length(lost), height = 3 + 0.3 * n_terms, limitsize = FALSE)
