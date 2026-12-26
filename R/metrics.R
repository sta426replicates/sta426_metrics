# Metrics for one DE result against the dataset's consensus truth.
# Pure functions: no file or argument handling here.
#
# Inputs
#   de     data.frame(gene, logFC, pvalue, padj)    sta426_de; NA = not tested
#   truth  data.frame(gene, is_DE, logFC, padj, n_called)   sta426_truth
#
# Conventions
#   * A gene is called when padj < alpha (strict, as in sta426_truth and sta426_de).
#     Untested genes (NA padj) are not called.
#   * Observed FDR is FP / called, and NA when nothing is called (undefined), as in
#     the plan. n_called is reported next to it. The FDR-TPR curve instead uses 0
#     at thresholds where nothing is called, so that every curve starts at (0, 0).
#   * A gene missing from the truth table counts as not DE.
#   * TPR bins use |log2FC| of the truth (median over the four methods on all
#     replicates), so a gene is in the same bin for every method and every n.

# ---- helpers ------------------------------------------------------------------

fc_bin <- function(abs_lfc, breaks) {
  labs <- paste0("[", head(breaks, -1), ", ", tail(breaks, -1), ")")
  cut(abs_lfc, breaks = breaks, labels = labs, right = FALSE, include.lowest = TRUE)
}

metric_row <- function(metric, value, fc_bin = NA_character_) {
  data.frame(metric = metric, fc_bin = fc_bin, value = as.numeric(value),
             stringsAsFactors = FALSE)
}

safe_cor <- function(x, y, method) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 3) return(NA_real_)
  suppressWarnings(stats::cor(x[ok], y[ok], method = method))
}

is_called <- function(padj, alpha) !is.na(padj) & padj < alpha

# The truth's DE calls. sta426_truth stores the 3rd-smallest padj of the four
# methods, so `padj < t` re-thresholds the consensus without rerunning it.
truth_calls <- function(truth, truth_alpha = NULL) {
  if (is.null(truth_alpha)) as.logical(truth$is_DE) else is_called(truth$padj, truth_alpha)
}

# ---- metrics ------------------------------------------------------------------

# Counts that need no truth.
basic_metrics <- function(de, alpha) {
  tested <- !is.na(de$pvalue)
  called <- is_called(de$padj, alpha)
  rbind(
    metric_row("n_genes", nrow(de)),
    metric_row("n_tested", sum(tested)),
    metric_row("n_called", sum(called)),
    metric_row("frac_called", if (any(tested)) sum(called) / sum(tested) else NA),
    metric_row("frac_p_below_alpha", if (any(tested)) mean(de$pvalue[tested] < alpha) else NA)
  )
}

pvalue_histogram <- function(de, n_bins = 20) {
  p <- de$pvalue[!is.na(de$pvalue)]
  br <- seq(0, 1, length.out = n_bins + 1)
  counts <- if (length(p)) as.integer(table(cut(p, br, include.lowest = TRUE))) else integer(n_bins)
  data.frame(bin_lower = head(br, -1), bin_upper = tail(br, -1), count = counts)
}

# Align the truth to the DE result's gene order.
align_truth <- function(de, truth, truth_alpha = NULL) {
  t <- truth[match(de$gene, truth$gene), , drop = FALSE]
  de_true <- truth_calls(t, truth_alpha)
  list(is_de = !is.na(de_true) & de_true, logFC = t$logFC)
}

truth_metrics <- function(de, truth, alpha, fc_breaks, truth_alpha = NULL) {
  a <- align_truth(de, truth, truth_alpha)
  called <- is_called(de$padj, alpha)
  tp <- sum(called & a$is_de); fp <- sum(called & !a$is_de); n_true <- sum(a$is_de)

  out <- rbind(
    metric_row("n_truth_de", n_true),
    metric_row("tp", tp),
    metric_row("fp", fp),
    metric_row("tpr", if (n_true > 0) tp / n_true else NA),
    metric_row("observed_fdr", if (tp + fp > 0) fp / (tp + fp) else NA),
    # Correlation of log2FC with the truth: all genes, and truth-DE genes only.
    metric_row("logfc_pearson", safe_cor(de$logFC, a$logFC, "pearson")),
    metric_row("logfc_spearman", safe_cor(de$logFC, a$logFC, "spearman")),
    metric_row("logfc_pearson_truthde", safe_cor(de$logFC[a$is_de], a$logFC[a$is_de], "pearson")),
    # Median absolute error of log2FC on truth-DE genes (shrinkage shows up here).
    metric_row("logfc_mae_truthde", if (n_true > 0)
      stats::median(abs(de$logFC[a$is_de] - a$logFC[a$is_de]), na.rm = TRUE) else NA)
  )

  # TPR by |log2FC| of the truth, among truth-DE genes.
  bins <- fc_bin(abs(a$logFC[a$is_de]), fc_breaks)
  for (b in levels(bins)) {
    in_bin <- !is.na(bins) & bins == b
    out <- rbind(out,
      metric_row("n_truth_de", sum(in_bin), b),
      metric_row("tpr", if (sum(in_bin) > 0) mean(called[a$is_de][in_bin]) else NA, b))
  }
  out
}

# FDR-TPR curve over padj thresholds (the quantity iCOBRA's fdrtprcurve plots).
# 0.01/0.05/0.1 are always included so the summary can mark them on the curve.
fdr_tpr_curve <- function(de, truth, truth_alpha = NULL,
                          thresholds = sort(unique(c(10^seq(-6, 0, length.out = 49),
                                                     0.01, 0.05, 0.1)))) {
  a <- align_truth(de, truth, truth_alpha)
  padj <- ifelse(is.na(de$padj), Inf, de$padj)
  n_true <- sum(a$is_de)
  do.call(rbind, lapply(thresholds, function(t) {
    called <- padj < t
    tp <- sum(called & a$is_de); fp <- sum(called & !a$is_de)
    data.frame(threshold = t, n_called = tp + fp,
               tpr = if (n_true > 0) tp / n_true else NA_real_,
               fdr = fp / max(tp + fp, 1))
  }))
}

# ---- entry point --------------------------------------------------------------

compute_all_metrics <- function(de, truth, alpha = 0.05,
                                fc_breaks = c(0, 0.5, 1, 2, Inf), truth_alpha = NULL) {
  stopifnot(all(c("gene", "logFC", "pvalue", "padj") %in% names(de)))
  stopifnot(all(c("gene", "is_DE", "logFC", "padj") %in% names(truth)))
  list(
    scores = rbind(basic_metrics(de, alpha),
                   truth_metrics(de, truth, alpha, fc_breaks, truth_alpha)),
    curves = fdr_tpr_curve(de, truth, truth_alpha),
    pvalue_hist = pvalue_histogram(de),
    called_genes = de$gene[is_called(de$padj, alpha)]
  )
}
