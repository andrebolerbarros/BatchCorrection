# Batch Correction

Notes on regression-based removal of batch effects from bulk RNA-seq expression data, keeping explicit control over which design covariates are treated as **batch** (technical, removed) and which as **signal** (biological, preserved).

A worked example on **simulated** counts is in [`workflow/98_notebooks/01_batch_correction_simulated.qmd`](workflow/98_notebooks/01_batch_correction_simulated.qmd) ([rendered HTML](workflow/98_notebooks/01_batch_correction_simulated.html), download to view). It shows the effect of batch before and after correction, checks a hand-written regression against `limma::removeBatchEffect()`, and shows why a batch confounded with condition cannot be corrected.

## The idea

For a design with biological covariates (e.g. `Condition`, `CellType`) and a technical covariate (e.g. `DatasetID`):

1. Build one design matrix for the covariates to keep and one for the batch covariates, and combine them.
2. Transform counts to log-CPM with precision weights (`edgeR::DGEList()` + `calcNormFactors()` + `limma::voom()`).
3. Fit a linear model with `limma::lmFit()` on the combined design and take only the **batch coefficients**.
4. Subtract the fitted batch effect from the log-expression values, then rescale if a linear scale is needed.

This is conceptually what `limma::removeBatchEffect()` does; writing it out manually makes the design matrix, and therefore what counts as batch versus signal, explicit.

## Cautions when using the approach

- `voom()` expects **raw counts**; give it normalised or already-transformed values and the weights are wrong.
- Corrected values are for visualisation and clustering. For differential expression, include the batch term in the model instead of testing on corrected data.
- If a batch is confounded with a biological covariate (e.g. each condition was run in a single batch), the batch effect cannot be separated from the biology: it either cannot be removed, or removing it takes the signal with it.
- The corrected log-scale matrix can be back-transformed (`2^x`), but any offset used to match the original scale is ad hoc and should be checked against `limma::removeBatchEffect()`.

## Contents

```
BatchCorrection/
├── README.md
├── LICENSE
└── workflow/
    └── 98_notebooks/
        ├── 01_batch_correction_simulated.qmd    # source
        └── 01_batch_correction_simulated.html   # rendered, self-contained
```

## Requirements

R with `edgeR` and `limma` (Bioconductor) and `ggplot2`, `dplyr`, `tidyr`, `patchwork`; Quarto to render. The saved render used R 4.6.2, edgeR 5.0.0, limma 4.0.0, ggplot2 4.0.4, dplyr 1.2.1, tidyr 1.3.2 and patchwork 1.3.2 (see the session info at the end of the notebook). No data files are needed.

```bash
quarto render workflow/98_notebooks/01_batch_correction_simulated.qmd
```

## Possible extensions

Compare with ComBat / ComBat-seq (`sva`) and RUV.

## License

MIT — see [`LICENSE`](./LICENSE).
