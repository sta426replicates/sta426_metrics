#!/usr/bin/env Rscript
# Metrics stage: score one DE result against the dataset's consensus truth.
#
# Inputs   --de.results   de_results.tsv  (sta426_de: gene, logFC, pvalue, padj)
#          --sub.info     subsample.json  (sta426_subsample: n, seed, samples)
#          --truth.table  truth.tsv       (sta426_truth: gene, is_DE, logFC, padj, n_called)
# Params   --alpha 0.05            DE call: padj < alpha
#          --fc_breaks 0,0.5,1,2,Inf   bins of |truth log2FC| for TPR
#          --truth_alpha A         optional: re-threshold the truth at padj < A
#                                  (default: the truth's own is_DE)
# Outputs  metrics.scores  scores.json  scalar metrics, FDR-TPR curve, p-value histogram
#          metrics.calls   calls.txt    genes called (padj < alpha), one per line
#
# Called by omnibenchmark >= 0.8 as
#   run.R --output_dir DIR --name ID --output metrics.scores=PATH --output metrics.calls=PATH \
#         --de.results F --sub.info F --truth.table F [--alpha A] [--fc_breaks B] [--truth_alpha T]

local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  here <- dirname(normalizePath(f[1]))
  source(file.path(here, "R", "cli.R"))
  source(file.path(here, "R", "metrics.R"))
}, envir = globalenv())
suppressPackageStartupMessages(library(jsonlite))

opt <- parse_ob_args()
require_args(opt, c("de.results", "sub.info", "truth.table"))
alpha <- num_arg(opt, "alpha", 0.05)
truth_alpha <- if (is.null(opt$truth_alpha)) NULL else as.numeric(opt$truth_alpha)
fc_breaks <- if (is.null(opt$fc_breaks)) c(0, 0.5, 1, 2, Inf) else
  as.numeric(strsplit(opt$fc_breaks, ",", fixed = TRUE)[[1]])

de <- read.delim(opt$de.results, stringsAsFactors = FALSE)
sub_info <- fromJSON(opt$sub.info)
truth <- read.delim(opt$truth.table, stringsAsFactors = FALSE)
need <- c("gene", "is_DE", "logFC", "padj")
if (!all(need %in% names(truth))) {
  stop("truth.tsv needs columns ", paste(need, collapse = ", "),
       "; found ", paste(names(truth), collapse = ", "))
}

res <- compute_all_metrics(de, truth, alpha, fc_breaks, truth_alpha)

write_json(list(
  module = opt$name,
  n = sub_info$n,
  seed = sub_info$seed,
  alpha = alpha,
  truth_alpha = truth_alpha,
  fc_breaks = as.character(fc_breaks),
  scores = res$scores,
  curves = res$curves,
  pvalue_hist = res$pvalue_hist
), output_path(opt, "metrics.scores", "scores.json"),
  auto_unbox = TRUE, digits = NA, na = "null", null = "null")
writeLines(res$called_genes, output_path(opt, "metrics.calls", "calls.txt"))

s <- res$scores
message(sprintf("%s: n=%s seed=%s, %d called, TPR %.3f, observed FDR %.3f",
                opt$name, sub_info$n, sub_info$seed, length(res$called_genes),
                s$value[s$metric == "tpr" & is.na(s$fc_bin)],
                s$value[s$metric == "observed_fdr"]))
