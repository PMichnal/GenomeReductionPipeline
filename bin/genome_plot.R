#!/usr/bin/env Rscript
# genome size vs GC%
# usage: genome_plot.R <seqkit stats tsv> <annotation_long.tsv>

library(ggplot2)

args  <- commandArgs(trailingOnly = TRUE)
stats <- read.delim(args[1], check.names = FALSE)
stats$genome <- sub("\\.fna$", "", basename(stats$file))

info <- unique(read.delim(args[2])[, c("clade", "lifestyle", "genome")])
d    <- merge(stats, info, by = "genome")

p <- ggplot(d, aes(sum_len / 1e6, `GC(%)`, colour = lifestyle, shape = clade)) +
  geom_point(size = 3) +
  labs(x = "Genome size (Mb)", y = "GC (%)") +
  theme_bw()

ggsave("genome_size_gc.pdf", p, width = 6, height = 4.5)
