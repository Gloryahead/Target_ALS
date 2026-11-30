#!/usr/bin/env Rscript
# Top mutated genes per set: fraction of each group's subjects with a HIGH/MODERATE snpEff variant in the gene.
# Input: gene_counts.csv from scripts/gene_burden.py (counts only, no IDs). One panel per set; sets never combined.
suppressPackageStartupMessages({library(optparse); library(dplyr); library(readr); library(ggplot2)})
opt <- parse_args(OptionParser(option_list = list(
  make_option("--counts", type = "character"), make_option("--outdir", type = "character"),
  make_option("--top", type = "integer", default = 20))), positional_arguments = FALSE)
d <- read_csv(opt$counts, show_col_types = FALSE) %>% filter(!is.na(frac_carriers))
dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)
grp_cols <- c(ALS = "#c0392b", Control = "#2c3e50")
for (s in unique(d$set)) {
  x <- d %>% filter(set == s)
  top <- x %>% group_by(gene) %>% summarise(m = max(frac_carriers), .groups = "drop") %>%
    slice_max(m, n = opt$top, with_ties = FALSE) %>% pull(gene)
  x <- x %>% filter(gene %in% top) %>% mutate(gene = factor(gene, levels = rev(top)))
  p <- ggplot(x, aes(gene, frac_carriers, fill = group)) +
    geom_col(position = "dodge") + coord_flip() +
    scale_fill_manual(values = grp_cols) +
    labs(title = paste("Most frequently mutated genes -", s),
         subtitle = "HIGH/MODERATE snpEff impact; no population-frequency filter (common variants included)",
         x = NULL, y = "fraction of the group's subjects", caption = "Descriptive; groups differ in size; cells < 5 omitted.") +
    theme_bw(base_size = 11)
  ggsave(file.path(opt$outdir, paste0("top_mutated_genes_", s, ".png")), p, width = 8, height = 7, dpi = 200)
}
