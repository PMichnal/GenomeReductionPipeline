#!/usr/bin/env Rscript
# Heatmap: % of the clade reference's genes kept in every KEGG pathway
# usage: heatmap.R clade annotation_long.tsv
library(ggplot2)

args <- commandArgs(trailingOnly = TRUE)
cl <- args[1]
d <- read.delim(args[2], colClasses = c(taxon = "character"))
d <- d[d$clade == cl, ]

# pathways to show: KEGG id, name, group (edit this list to add or remove rows)
paths <- read.csv(strip.white = TRUE, text = "
term,name,group
map03010,Ribosome,Genetic information
map00970,Aminoacyl-tRNA biosynthesis,Genetic information
map03030,DNA replication,Genetic information
map03018,RNA degradation,Genetic information
map03060,Protein export,Genetic information
map03410,Base excision repair,Genetic information
map03430,Mismatch repair,Genetic information
map03440,Homologous recombination,Genetic information
map00400,Phe/Tyr/Trp biosynthesis,Amino acids
map00300,Lysine biosynthesis,Amino acids
map00290,Val/Leu/Ile biosynthesis,Amino acids
map00220,Arginine biosynthesis,Amino acids
map00340,Histidine metabolism,Amino acids
map00270,Cys/Met metabolism,Amino acids
map00260,Gly/Ser/Thr metabolism,Amino acids
map00250,Ala/Asp/Glu metabolism,Amino acids
map00010,Glycolysis,Carbon and energy
map00020,TCA cycle,Carbon and energy
map00030,Pentose phosphate pathway,Carbon and energy
map00190,Oxidative phosphorylation,Carbon and energy
map00500,Starch and sucrose metabolism,Carbon and energy
map00910,Nitrogen metabolism,Carbon and energy
map00920,Sulfur metabolism,Carbon and energy
map00230,Purine metabolism,Nucleotides and cofactors
map00240,Pyrimidine metabolism,Nucleotides and cofactors
map00740,Riboflavin metabolism,Nucleotides and cofactors
map00770,Pantothenate and CoA biosynthesis,Nucleotides and cofactors
map00780,Biotin metabolism,Nucleotides and cofactors
map00790,Folate biosynthesis,Nucleotides and cofactors
map00550,Peptidoglycan biosynthesis,Cell envelope and lipids
map00540,Lipopolysaccharide biosynthesis,Cell envelope and lipids
map00061,Fatty acid biosynthesis,Cell envelope and lipids
map00071,Fatty acid degradation,Cell envelope and lipids
map00564,Glycerophospholipid metabolism,Cell envelope and lipids
map02010,ABC transporters,Environment
map02020,Two-component system,Environment
map02060,Phosphotransferase system (PTS),Environment
map02030,Bacterial chemotaxis,Environment
map02040,Flagellar assembly,Environment
")

genomes <- unique(d[, c("clade", "taxon", "lifestyle", "genome")])
p <- d[d$type == "pathway", ]
if (nrow(p) == 0) stop("no rows with type == 'pathway' for ", cl, " in ", args[2])

# reference of a clade = its free-living genome with the most annotated terms
free <- d[d$lifestyle == "free-living", ]
ref <- sapply(split(free$genome, free$clade), function(g) names(which.max(table(g))))

# all genome x pathway pairs; a pathway missing from the table means 0 genes
m <- merge(genomes, paths)
key <- paste(p$genome, p$term)
count <- function(genome, term) {
    n <- p$n_proteins[match(paste(genome, term), key)]
    ifelse(is.na(n), 0, n)
}
m$n <- count(m$genome, m$term)
m$n_ref <- count(ref[m$clade], m$term)
# NA (grey) = the reference itself has no genes in this pathway
m$kept <- ifelse(m$n_ref > 0, pmin(100, 100 * m$n / m$n_ref), NA)

m$name <- factor(m$name, levels = rev(paths$name))
m$group <- factor(m$group, levels = unique(paths$group))
m$lifestyle <- factor(m$lifestyle, levels = c("free-living", "endosymbiont"))

plot <- ggplot(m, aes(genome, name, fill = kept)) +
    geom_tile(colour = "white", linewidth = 0.4) +
    geom_text(aes(label = round(kept), colour = kept > 55), size = 2.5, na.rm = TRUE) +
    facet_grid(group ~ clade + lifestyle, scales = "free", space = "free",
               labeller = labeller(group = label_wrap_gen(14))) +
    scale_fill_gradient(low = "#eef4fb", high = "#0b3c78", limits = c(0, 100),
                        na.value = "grey80", name = "% of reference\ngenes kept") +
    scale_colour_manual(values = c("FALSE" = "grey20", "TRUE" = "white"), guide = "none") +
    labs(x = NULL, y = NULL, title = "KEGG pathways kept relative to the free-living reference",
         caption = paste("Reference (100%):", paste(ref, collapse = ", "))) +
    theme_minimal(base_size = 10) +
    theme(panel.grid = element_blank(),
          axis.text.x = element_text(angle = 45, hjust = 1),
          strip.text.y = element_text(angle = 0, hjust = 0),
          plot.title.position = "plot")

ggsave(paste0(cl, "_pathway_heatmap.pdf"), plot, width = 6.5 + 0.45 * nrow(genomes), height = 10)
