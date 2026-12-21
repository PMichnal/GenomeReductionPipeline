#!/usr/bin/env Rscript
# usage: heat_mapa_drzewo.R clade species_tree.nwk annotation_long.tsv
library(dplyr)
library(ggplot2)
library(ggtree)
library(ape)

args <- commandArgs(trailingOnly = TRUE)
cl <- args[1]
tree <- read.tree(args[2])
dane <- read.delim(args[3]) %>% filter(clade == cl, type == "pathway")

reference_genome <- dane %>% filter(lifestyle == "free-living") %>%
  count(genome) %>% slice_max(n, n = 1, with_ties = FALSE) %>% pull(genome)

tree <- ape::root(tree, outgroup = reference_genome, resolve.root = TRUE)

kegg_pathways <- read.delim("https://rest.kegg.jp/list/pathway", header = FALSE,
                            col.names = c("term", "process"))

kegg_dane <- dane %>%
  filter(term %in% term[genome == reference_genome]) %>%
  group_by(term) %>%
  mutate(prot_perc = n_proteins / n_proteins[genome == reference_genome]) %>%
  ungroup() %>%
  left_join(kegg_pathways, by = "term") %>%
  mutate(process = coalesce(process, term))


m <- as.data.frame.matrix(xtabs(prot_perc ~ genome + process, kegg_dane))
m <- m[, order(colMeans(m))]

p <- ggtree(tree, branch.length = "none") + geom_tiplab(size = 3, align = TRUE)
maptree <- gheatmap(p, m, offset = 9, width = ncol(m) / 15, colnames_angle = 90,
                    colnames_offset_y = 0, hjust = 1, font.size = 2.5, color = NA) +
  scale_fill_gradient(low = "blue", high = "green", name = "genes vs\nreference") +
  scale_y_continuous(expand = expansion(add = c(15, 1))) +
  labs(title = paste(cl, "- reference:", reference_genome))

ggsave(paste0(cl, "_tree.pdf"), maptree,
       width = 8 + ncol(m) / 6, height = 6 + Ntip(tree) / 4, limitsize = FALSE)
