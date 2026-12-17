# https://davetang.org/muse/2018/05/15/making-a-heatmap-in-r-with-the-pheatmap-package/
library(optparse)
suppressMessages(suppressWarnings(library(optparse)))
suppressMessages(suppressWarnings(library(pheatmap)))
suppressMessages(suppressWarnings(library(dendextend)))

################################################################################

option_list = list(

  make_option(c("-i", "--input"),
              type="character",
              help="input data matrix file",
              metavar="character"),

  make_option(c("-o", "--output"),
              type="character",
              help="output plot file",
              metavar="character"));

opt_parser = OptionParser(option_list=option_list);
opt = parse_args(opt_parser);

otu_table_txt = opt$input
output_plot   = opt$output

otu_df = read.csv(file = otu_table_txt, sep = '\t', header = TRUE, row.names=1)

# plot and save
pdf(output_plot, width =36,  height =72)
my_heatmap <- pheatmap(otu_df, na_col='#000000', cluster_rows=TRUE, cluster_cols=TRUE)
invisible(dev.off())
rm(list=ls())
