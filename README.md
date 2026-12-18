# TRACE

**TRACE** (**T**ime-resolved **R**egulatory **A**nalysis and **C**ausal **E**valuation) is an R package for inferring developmental regulatory networks from temporal expression and regulon-activity data.

The package implements:

- temporal expression modelling with ImpulseDE2;
- stage-adjacent regulon–TF candidate-link construction;
- recursive dynamic-chain reconstruction;
- first- and second-order in silico perturbation scoring;
- top-five (configurable) regulator prioritization at each stage;
- Impulse-curve or supervised-pseudotime time series; and
- AIC-selected lag orders and Granger-causality testing.

Granger-tested edges describe temporal predictive relationships. They are not standalone evidence of direct physical regulation.

## Package layout

- `R/input.R`: input validation and sample alignment.
- `R/impulse.R`: temporal fitting and TF summaries.
- `R/links.R`: candidate links, scores, complete chains, and full-chain frequencies.
- `R/perturb.R`: perturbation scores and top-regulator networks.
- `R/granger.R`: Impulse/psupertime series and Granger tests.
- `R/run.R`: the end-to-end `run_TRACE()` interface and result export.

## Installation

Install the required dependencies in your R library. The supplied reference workflow used **ImpulseDE2 1.6.0**, **vars 1.6.1**, and **lmtest 0.9.37**.

```r
install.packages(c("lmtest", "vars", "BiocManager", "remotes"))
BiocManager::install(c(
  "Biobase", "BiocParallel", "ComplexHeatmap", "circlize",
  "cowplot", "DESeq2", "S4Vectors", "SummarizedExperiment"
))

# Archived source for the version used by the reference workflow
install.packages(
  "https://bioconductor.org/packages/3.8/bioc/src/contrib/Archive/ImpulseDE2/ImpulseDE2_1.6.0.tar.gz",
  repos = NULL,
  type = "source"
)
```

For optional supervised-pseudotime analysis, also install `SingleCellExperiment` and `psupertime`. Record their versions in your analysis session.

### Install from GitHub

Install the current development version with:

```r
remotes::install_github("Cui-GZLab/TRACE", build_vignettes = FALSE)
```

To install the source package attached to Release `v0.1.1`:

```r
install.packages(
  "https://github.com/Cui-GZLab/TRACE/releases/download/v0.1.1/TRACE_0.1.1.tar.gz",
  repos = NULL,
  type = "source"
)
```

### Install from a local source directory

Build and install TRACE from the package directory:

```bash
R CMD build TRACE
R CMD INSTALL TRACE_0.1.1.tar.gz
```

Or install directly without building a tarball:

```bash
R CMD INSTALL TRACE
```

## Input objects

TRACE uses genes/regulons in rows and samples in columns. The paths below illustrate the development demo data; these large data files are not bundled with the R package.

```r
expression_tpm <- readRDS("test_data/traj.Endo_try.every517_sample210.exp.TPM.52812.rds")

# The demo CSV stores samples in rows and regulons in columns.
regulon_auc <- read.csv(
  "test_data/traj.Endo_try.every517_sample4678.regulon210.csv",
  row.names = 1,
  check.names = FALSE
)
regulon_auc <- t(as.matrix(regulon_auc))

sample_metadata <- read.csv(
  "test_data/try.endo.517.meta.demo.csv",
  row.names = 1,
  check.names = FALSE
)
regulon_targets <- readRDS(
  "test_data/E3.5_E8.75_s17.regulon.Targets.pairs.Freq.rds"
)
tf_catalog <- read.table("test_data/allTFs_mm.scenic1860.txt")$V1

input <- trace_data(
  expression_tpm = expression_tpm,
  regulon_auc = regulon_auc,
  sample_metadata = sample_metadata,
  regulon_targets = regulon_targets,
  tf_catalog = tf_catalog,
  stages = trace_default_stages(start = "E5.5", end = "E8.75")
)
input
```

## Reproduce the supplied demo workflow

```r
library(TRACE)

fit <- run_TRACE(
  data = input,
  alpha = 1,
  beta = 1,
  gamma = 10,
  score_mode = "power",
  perturbation_mode = "demo",
  chain_set = "all",
  time_series = "impulse",
  max_lag = 24,
  top_n = 5,
  n_cores = 1
)

fit
export_trace_results(fit, "results/TRACE")
```

The principal outputs are:

```r
fit$perturbation
fit$key_regulators
fit$key_edges
fit$network_edges
fit$granger
```

## Supervised-pseudotime workflow

After installing `SingleCellExperiment` and `psupertime`:

```r
fit_psupertime <- run_TRACE(
  data = input,
  score_mode = "power",
  perturbation_mode = "robust",
  time_series = "psupertime",
  top_n = 5
)
```

In this mode, genes expressed at TPM > 5 in at least three samples are used for psupertime model fitting. The default maximum lag is `round(2 * mean(samples per stage))`.

## Compatibility choices

The original scripts and the Methods draft are not identical. TRACE makes the choices explicit rather than silently mixing them.

| Option | Demo-compatible setting | Alternative |
|---|---|---|
| Regulon score | `score_mode = "power"`: `gamma^AUC` | `score_mode = "linear"`: `gamma * AUC` |
| Chains used for perturbation | `chain_set = "all"` | `chain_set = "above_mean"` |
| Granger time series | `time_series = "impulse"`, 100 fitted points | `time_series = "psupertime"` |
| Maximum lag | `max_lag = 24` | Stage-aware default in psupertime mode |
| Incomplete target sets | `perturbation_mode = "demo"` | `perturbation_mode = "robust"` |

`demo` perturbation compatibility reproduces the original indexing behavior, including missing targets or scores in some incomplete target configurations. For new analyses, inspect `fit$perturbation` carefully and consider `perturbation_mode = "robust"`.

Samples are grouped by stage but retain their expression-matrix order within each stage, matching the reference workflow. Demo-compatible top-regulator selection also removes incomplete perturbation rows before ranking. `fit$granger` retains all candidate pairs with an explicit `status`; the original reference CSV contains only rows with `status == "ok"`.

## Stepwise analysis for large data

```r
temporal <- fit_temporal_dynamics(input, n_cores = 4)
dynamic_tfs <- summarize_dynamic_tfs(temporal, input)
links <- build_regulon_links(dynamic_tfs, input)
scored_links <- score_regulon_links(links, score_mode = "power")
chains <- build_dynamic_chains(scored_links, input$stages)
chain_frequencies <- recalculate_chain_frequencies(chains, input$stages)
perturbation <- calculate_perturbation(
  chain_frequencies,
  input$stages,
  compatibility = "demo"
)
key_regulators <- select_key_regulators(perturbation, 5, input$stages)
key_edges <- select_key_edges(scored_links, key_regulators, input$stages)
series <- infer_impulse_series(
  temporal,
  unique(c(key_edges$Regulon, key_edges$TFs))
)
granger <- test_granger_network(series, key_edges, max_lag = 24)
```

Large intermediate objects are only retained by `run_TRACE()` when `keep_intermediates = TRUE`.

## Development checks

```r
roxygen2::roxygenise("TRACE")
```

```bash
R CMD build TRACE
R CMD check TRACE_0.1.1.tar.gz
```

## Citation and license

To obtain the package citation after installation:

```r
citation("TRACE")
```

TRACE is released under the MIT license. See `LICENSE.md` for the full text and `NEWS.md` for version changes.
