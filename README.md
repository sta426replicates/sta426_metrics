# sta426_metrics

Omnibenchmark **metrics** module for the STA426 replicate benchmark. It scores
one DE result (one dataset x method x n x seed) against the dataset's consensus
truth. Written for omnibenchmark 0.8.x (`api_version: "0.8.0"`).

## Interface

```
run.R --output_dir DIR --name ID \
      --output metrics.scores=PATH --output metrics.calls=PATH \
      --de.results de_results.tsv --sub.info subsample.json --truth.table truth.tsv \
      [--alpha 0.05] [--fc_breaks 0,0.5,1,2,Inf] [--truth_alpha T]
```

Arguments are parsed in base R (`R/cli.R`), so the module needs only `jsonlite`.

| Input | From | Columns used |
|---|---|---|
| `de.results` | sta426_de | `gene`, `logFC`, `pvalue`, `padj` |
| `sub.info` | sta426_subsample | `n`, `seed` |
| `truth.table` | sta426_truth | `gene`, `is_DE`, `logFC`, `padj` |

`--truth_alpha T` re-thresholds the truth at `padj < T` (sta426_truth stores the
3rd-smallest padj, so this means ">= 3 of 4 methods below T"). Without it the
truth's own `is_DE` is used.

| Output | File | Content |
|---|---|---|
| `metrics.scores` | `scores.json` | `scores` (long: `metric`, `fc_bin`, `value`), `curves` (FDR-TPR points), `pvalue_hist` (20 bins), `n`, `seed`, `alpha` |
| `metrics.calls` | `calls.txt` | genes with `padj < alpha`, one per line (for the stability in the summary) |

## Metrics

| Metric | Definition |
|---|---|
| `n_tested`, `n_called`, `frac_called` | genes with a p-value; genes with `padj < alpha`; their ratio |
| `frac_p_below_alpha` | share of raw p-values below alpha |
| `n_truth_de` | truth-DE genes (overall and per fold-change bin) |
| `tp`, `fp` | called genes that are / are not truth-DE |
| `tpr` | TP / truth-DE, overall and per bin of the truth's `|log2FC|` |
| `observed_fdr` | FP / called; `NA` (undefined) when nothing is called |
| `logfc_pearson`, `logfc_spearman` | log2FC vs the truth's, all genes finite in both |
| `logfc_pearson_truthde`, `logfc_mae_truthde` | the same on truth-DE genes; median absolute error |
| curve `tpr`, `fdr` | at 52 padj thresholds from 1e-6 to 1, including 0.01, 0.05 and 0.1; here `fdr` is 0 when nothing is called |

A gene is called at `padj < alpha` (strict, like sta426_truth). Untested genes
(`NA` padj) are not called. A gene missing from the truth counts as not DE.
